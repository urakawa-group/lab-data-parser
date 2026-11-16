"""Calibration standards and their measurements (lab_data_parser.chromatography.standards)."""

import logging
from pathlib import Path

import numpy as np
import pytest

from lab_data_parser.chromatography import CalibrationStandards, GCData

RESULT_SET = Path(__file__).parent / "agilent" / "ezchrom-test-data" / "2025-05-15 16-10-24 (GMT +02-00).rslt"

STANDARDS = f"""
species_convention = "standard"
composition_unit = "%"
instrument = "test GC"

[retention_time_min.tcd]
CO2 = 5.34

[standards.mix]
name = "test mix"
balance = "N2"
composition = {{ CO2 = 20.0, H2 = 60.0, MeOH = 0.1, CO = 1.0, N2 = 18.9 }}
measurement = {{ path = "{RESULT_SET.as_posix()}", format = "ezchrom_rslt", injections = 1 }}

[standards.bottle]
composition = {{ Ar = 100.0 }}
"""


def write(tmp_path, text=STANDARDS):
    path = tmp_path / "standards.toml"
    path.write_text(text, encoding="utf-8")
    return path


def test_standards_are_read_with_their_convention(tmp_path):
    standards = CalibrationStandards.from_toml(write(tmp_path))
    assert standards.ids == ["mix", "bottle"]
    assert standards.species_convention.name == "standard"
    assert standards.get_composition("mix")["MeOH"] == 0.1
    assert standards.retention_time == {"tcd": {"CO2": pytest.approx(320.4)}}
    assert standards.info == {"instrument": "test GC"}


@pytest.mark.parametrize("text, message", [
    ('species_convention = "standard"\n[standards.a]\ncomposition = { Methanol = 1.0 }', "Not canonical"),
    ('[standards.a]\nbalance = "Ar"\ncomposition = { N2 = 100.0 }', "balance"),
    ('[standards.a]\ncomposition = { N2 = -1.0 }', "negative"),
])
def test_invalid_standards_are_refused(tmp_path, text, message):
    with pytest.raises(ValueError, match=message):
        CalibrationStandards.from_toml(write(tmp_path, text))


def test_load_renames_with_the_convention(tmp_path):
    standards = CalibrationStandards.from_toml(write(tmp_path))
    data = standards.load("mix")
    assert "MeOH" in data.ds.coords["species_name"].values
    assert data.ds.attrs["calibration_standard"] == "mix"
    assert list(standards.load_all()) == ["mix"]  # a standard without measurement is skipped
    with pytest.raises(KeyError, match="no measurement"):
        standards.load("bottle")


def test_measurement_checks(tmp_path):
    standards = CalibrationStandards.from_toml(write(tmp_path, STANDARDS.replace("injections = 1", "injections = 2")))
    with pytest.raises(ValueError, match="1 injections read, 2 described"):
        standards.load("mix")
    standards = CalibrationStandards.from_toml(write(tmp_path, STANDARDS.replace('"ezchrom_rslt"', '"unknown"')))
    with pytest.raises(KeyError, match="No reader"):
        standards.load("mix")


def test_response_table_holds_the_composition_species_only(tmp_path, caplog):
    standards = CalibrationStandards.from_toml(write(tmp_path))
    data = standards.load("mix")
    with caplog.at_level(logging.WARNING):
        table = standards.response_table({"mix": data})
    assert set(table["species"]) == {"CO2", "H2", "MeOH", "CO", "N2"}  # Ar, CH4, DME, MF are not in the mix
    assert "found on no detector" not in caplog.text
    co2 = table[(table["species"] == "CO2") & (table["detector"] == "tcd")].iloc[0]
    assert co2["amount"] == 20.0 and co2["amount_unit"] == "%"
    expected = data.get_amounts(detector="tcd", quantity="area")["CO2"].iloc[0]
    assert co2["response"] == pytest.approx(expected) and co2["response_unit"] == "detector unit s"
    with pytest.raises(ValueError, match="quantity"):
        standards.response_table({"mix": data}, quantity="volume")


def test_species_on_no_detector_is_reported(tmp_path, caplog):
    standards = CalibrationStandards.from_toml(write(tmp_path, STANDARDS.replace("CO = 1.0", "O2 = 1.0")))
    with caplog.at_level(logging.WARNING):
        table = standards.response_table()
    assert "O2" not in set(table["species"]) and "['O2'] found on no detector" in caplog.text


def test_without_a_convention_names_match_exactly(tmp_path):
    text = STANDARDS.replace('species_convention = "standard"\n', "").replace("MeOH", "Methanol")
    table = CalibrationStandards.from_toml(write(tmp_path, text)).response_table()
    assert "Methanol" in set(table["species"])
    assert np.isfinite(table["response"]).all()


def test_response_table_takes_any_gcdata(tmp_path):
    standards = CalibrationStandards.from_toml(write(tmp_path))
    data = standards.load("mix")
    other = GCData(ds=data.ds.assign_attrs(analysis_source="own integration"))
    assert set(standards.response_table({"mix": other})["analysis_source"]) == {"own integration"}


def test_measurement_root_points_elsewhere(tmp_path):
    text = STANDARDS.replace(f'path = "{RESULT_SET.as_posix()}"', f'path = "{RESULT_SET.name}"')
    text = f'measurement_root = "{RESULT_SET.parent.as_posix()}"\n' + text
    standards = CalibrationStandards.from_toml(write(tmp_path, text))
    assert standards.get_measurement_path("mix") == RESULT_SET
    assert "measurement_root" not in standards.info
    assert standards.load("mix").n_injections == 1
