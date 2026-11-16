"""Renishaw WiRe readers: the WDF binary and the plain-text export of the same measurement agree."""
import json
from pathlib import Path

import numpy as np
import pytest

from lab_data_parser.spectroscopy import RamanData, SpectroscopyData
from lab_data_parser.spectroscopy.raman import renishaw

FIXTURES = Path(__file__).parent / "renishaw"
WDF_532 = FIXTURES / "TiO2_532_1acc_01.wdf"
TXT_532 = FIXTURES / "TiO2_532_1acc_01.txt"
WDF_785 = FIXTURES / "TiO2_785_1acc_01.wdf"
TXT_785 = FIXTURES / "TiO2_785_1acc_01.txt"


def test_read_export_txt_keeps_every_row():
    raw = renishaw.read_export_txt(TXT_532)
    with open(TXT_532, encoding="utf-8") as handle:
        n_rows = sum(1 for line in handle if line.strip()) - 1  # minus the header
    assert len(raw["data"]) == n_rows
    assert list(raw["data"].columns) == ["wavenumber", "intensity"]
    assert raw["data"]["wavenumber"].dtype == float
    assert raw["meta"]["filename"] == TXT_532.name


def test_read_export_wdf_is_a_plain_result():
    wdf = renishaw.read_export_wdf(WDF_532)
    assert not isinstance(wdf, BaseException)
    assert wdf.x_unit == renishaw.UnitType.RamanShift
    assert wdf.data_unit == renishaw.UnitType.Counts
    assert wdf.wavenumber.ndim == 1 and wdf.data.shape[-1] == wdf.wavenumber.size
    assert 1e7 / wdf.laser_cm1 == pytest.approx(532.0, abs=1.0)
    assert wdf.acq_time is not None
    metadata = renishaw.wdf_metadata(wdf)
    json.dumps(metadata)  # JSON-safe, so it survives NetCDF
    assert metadata["scan_type"] == wdf.scan_type.name


@pytest.mark.parametrize("wdf_path, txt_path, excitation", [(WDF_532, TXT_532, 532.0), (WDF_785, TXT_785, 785.0)])
def test_wdf_and_txt_export_of_one_measurement_agree(wdf_path, txt_path, excitation):
    from_wdf = RamanData.from_renishaw_wdf(wdf_path)
    from_txt = RamanData.from_renishaw_txt(txt_path, excitation_wavelength_nm=excitation)
    assert type(from_wdf) is type(from_txt) is SpectroscopyData
    assert from_wdf.technique == from_txt.technique == "raman"
    assert from_wdf.excitation_wavelength_nm == pytest.approx(excitation, abs=1.0)
    assert from_wdf.n_spectral == from_txt.n_spectral
    np.testing.assert_allclose(np.sort(from_wdf.shift_per_cm), np.sort(from_txt.shift_per_cm), rtol=1e-5)
    np.testing.assert_allclose(from_wdf.sort().values, from_txt.sort().values, rtol=1e-5)


def test_from_renishaw_wdf_keeps_time_and_metadata(tmp_path):
    raman = RamanData.from_renishaw_wdf(WDF_532)
    assert raman.data_type == "counts"
    assert raman.tos_start is not None
    assert raman.metadata["instrument"] == "Renishaw"
    assert raman.metadata["acquisition_time"] == raman.tos_start.isoformat()
    assert raman.history[-1]["step"] == "from_renishaw_wdf"
    raman.to_netcdf(tmp_path / "raman.nc")
    back = SpectroscopyData.from_netcdf(tmp_path / "raman.nc")
    assert back.metadata == raman.metadata
    assert back.excitation_wavelength_nm == raman.excitation_wavelength_nm


# --------------------------------------------------------------------------- property sets


def _item(kind: str, key: int, payload: bytes, flags: int = 0) -> bytes:
    import struct
    return kind.encode() + bytes([flags]) + struct.pack("<H", key) + payload


def _text(kind: str, key: int, text: str | bytes) -> bytes:
    import struct
    raw = text.encode() if isinstance(text, str) else text
    return _item(kind, key, struct.pack("<I", len(raw)) + raw)


def test_read_pset_scopes_key_names_to_their_set():
    import struct
    inner = (_item("q", 0x8001, struct.pack("<d", 2242.3)) + _text("u", 0x8002, "x100")
             + _text("k", 0x8001, "XYZ Stage X Motor") + _text("k", 0x8002, "label"))
    other = _item("i", 0x8001, struct.pack("<i", 7)) + _text("k", 0x8001, "Field of view X")
    raw = (_item("p", 0x8001, struct.pack("<I", len(inner)) + inner)
           + _item("p", 0x8002, struct.pack("<I", len(other)) + other)
           + _text("u", 0x8003, "10")
           + _item("q", 1022, struct.pack("<d", 100.0))
           + _item("t", 431, struct.pack("<Q", 134390385301100000))
           + _item("?", 0x8004, b"\x01")
           + _item("i", 0x8005, struct.pack("<I", 3) + struct.pack("<3i", 1, 2, 3), flags=0x80)
           + _text("u", 1004, b"Z'\x03\x00binary")
           + _text("k", 0x8001, "logicalMotorPositions") + _text("k", 0x8002, "Microscope")
           + _text("k", 0x8003, "ND Transmission %") + _text("k", 0x8004, "flag") + _text("k", 0x8005, "list"))
    pset = renishaw.read_pset(raw)
    assert pset["logicalMotorPositions"] == {"XYZ Stage X Motor": 2242.3, "label": "x100"}
    assert pset["Microscope"] == {"Field of view X": 7}
    assert pset["ND Transmission %"] == "10"
    assert pset["objective magnification"] == 100.0
    assert pset["time"].startswith("2026-11-13T")
    assert pset["flag"] is True and pset["list"] == [1, 2, 3]
    assert pset["1004"] == "<10 bytes, not stored>"
    json.dumps(pset)


def test_wdf_keeps_the_instrument_state_and_a_vendor_neutral_summary(tmp_path):
    raman = RamanData.from_renishaw_wdf(WDF_785)
    acquisition = raman.acquisition
    assert acquisition["laser_power_percent"] == 34.0
    assert acquisition["objective"] == "x50 L" and acquisition["objective_magnification"] == 50.0
    assert acquisition["grating"] == "1500 l/mm (vis)"
    assert acquisition["stage_position_um"] == {"x": -5202.8, "y": -5871.0, "z": 932.9}
    assert acquisition["accumulations"] == 1
    assert acquisition["scan_duration_s"] == pytest.approx(1.318)
    # this file's measurement definition has another layout: no exposure guessed from it
    assert acquisition["exposure_time_s"] is None and acquisition["centre_shift_per_cm"] is None
    wire = raman.metadata["wire"]
    assert set(wire) == {"instrument_state", "acquisition", "measurement", "calibration", "zero_level_dark_current"}
    assert wire["instrument_state"]["logicalMotorPositions"]["XYZ Stage Z Motor"] == pytest.approx(932.9)

    raman.to_netcdf(tmp_path / "raman.nc")
    back = SpectroscopyData.from_netcdf(tmp_path / "raman.nc")
    assert back.acquisition == acquisition
    assert back.metadata["wire"] == json.loads(json.dumps(wire))
    assert raman.select_shift_range(100, 1000).acquisition == acquisition   # carried through processing


def test_acquisition_is_empty_without_a_reader_that_fills_it():
    spectrum = RamanData.from_arrays(np.linspace(100, 1000, 50), np.ones(50), excitation_wavelength_nm=785.0)
    assert spectrum.acquisition == {}
