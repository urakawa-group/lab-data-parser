"""Spikes: Whitaker-Hayes with a shape test, the algorithm registry, interpolation, and SpectroscopyData.find_spikes / despike."""
from pathlib import Path

import numpy as np
import pytest

from lab_data_parser import Pipeline, spikes
from lab_data_parser.kernels import lorentzian
from lab_data_parser.spectroscopy import RamanData, SpectroscopyData

RENISHAW = Path(__file__).parent / "spectroscopy" / "raman" / "renishaw"
SHIFT_PER_CM = np.linspace(100.0, 1300.0, 1001)          # 1.2 cm^-1 per point, like the inVia at 785 nm


def noisy_baseline(seed: int = 0, level: float = 2000.0) -> np.ndarray:
    rng = np.random.default_rng(seed)
    return level + 0.5 * (SHIFT_PER_CM - 100.0) + rng.normal(0.0, np.sqrt(level), SHIFT_PER_CM.size)


def with_spikes(values: np.ndarray, spikes_at: dict[int, int], height: float = 2000.0) -> np.ndarray:
    spiky = values.copy()
    for start, width in spikes_at.items():
        spiky[start:start + width] += height
    return spiky


def test_finds_spikes_one_to_five_points_wide_and_nothing_else():
    clean = noisy_baseline()
    spiky = with_spikes(clean, {100: 1, 300: 2, 500: 3, 900: 5})
    mask = spikes.whitaker_hayes(spiky)
    expected = np.zeros_like(mask)
    for start, width in {100: 1, 300: 2, 500: 3, 900: 5}.items():
        expected[start:start + width] = True
    np.testing.assert_array_equal(mask, expected)


def test_interpolation_restores_the_baseline_within_the_noise():
    clean = noisy_baseline()
    spiky = with_spikes(clean, {100: 1, 500: 3})
    cleaned = spikes.interpolate_spikes(spiky, spikes.whitaker_hayes(spiky))
    assert np.max(np.abs(cleaned - clean)) < 5 * np.sqrt(2000.0)
    np.testing.assert_array_equal(cleaned[:90], spiky[:90])


def test_narrow_strong_band_is_kept_by_default_but_eaten_by_the_plain_algorithm():
    # a band of 3 cm^-1 FWHM (2.5 points), 50 times the baseline noise: what sapphire at 418 cm^-1 looks like
    band = noisy_baseline() + lorentzian(SHIFT_PER_CM, 418.0, 3.0, 50 * np.sqrt(2000.0))
    assert not spikes.whitaker_hayes(band).any()
    assert spikes.whitaker_hayes(band, max_width=None, max_edge=None).any()


def test_a_wider_band_never_counts_as_a_spike():
    band = noisy_baseline() + lorentzian(SHIFT_PER_CM, 640.0, 15.0, 200 * np.sqrt(2000.0))
    assert not spikes.whitaker_hayes(band).any()


def test_plain_algorithm_maps_steps_onto_the_spike_point_itself():
    spiky = with_spikes(noisy_baseline(), {400: 1})
    mask = spikes.whitaker_hayes(spiky, max_width=None, max_edge=None)
    np.testing.assert_array_equal(np.flatnonzero(mask), [400])


def test_plain_algorithm_matches_ramanspy_up_to_its_index_offset():
    despike = pytest.importorskip("ramanspy.preprocessing.despike")
    spiky = with_spikes(noisy_baseline(), {200: 1, 600: 1})
    theirs = np.flatnonzero(despike._whitaker_hayes_spectrum(spiky.copy(), 3, 8) != spiky)
    ours = np.flatnonzero(spikes.whitaker_hayes(spiky, max_width=None, max_edge=None))
    np.testing.assert_array_equal(ours, [200, 600])
    np.testing.assert_array_equal(theirs, [199, 200, 599, 600])     # RamanSPy also replaces the point before


def test_steps_and_falling_edges_alone_are_not_spikes():
    step = noisy_baseline()
    step[500:] += 3000.0
    assert not spikes.whitaker_hayes(step).any()


def test_find_skips_non_finite_points_and_checks_its_arguments():
    spiky = with_spikes(noisy_baseline(), {300: 1})
    spiky[50:60] = np.nan
    mask = spikes.find(spiky)
    np.testing.assert_array_equal(np.flatnonzero(mask), [300])
    with pytest.raises(ValueError, match="unknown spike algorithm"):
        spikes.find(spiky, "median")
    with pytest.raises(TypeError, match="whitaker-hayes"):
        spikes.find(spiky, window=5)
    assert "whitaker-hayes" in spikes.ALGORITHMS


def test_find_spikes_on_a_series_a_map_and_a_descending_axis():
    clean = noisy_baseline()
    series = SpectroscopyData.from_arrays(SHIFT_PER_CM, np.stack([clean, with_spikes(clean, {250: 2})]),
                                          technique="raman", data_type="counts", tos=np.array([0.0, 10.0]))
    mask = series.find_spikes()
    assert mask.dims == series.ds["data"].dims and mask.name == "spike"
    assert not mask.values[0].any()
    np.testing.assert_allclose(np.sort(series.shift_per_cm[mask.values[1]]), SHIFT_PER_CM[250:252])

    descending = SpectroscopyData.from_arrays(SHIFT_PER_CM[::-1], with_spikes(clean, {250: 2})[::-1], technique="infrared")
    np.testing.assert_allclose(np.sort(descending.wavenumber_per_cm[descending.find_spikes().values]), SHIFT_PER_CM[250:252])

    data = np.stack([np.stack([clean, with_spikes(clean, {700: 1})])] * 2)       # (y, x, wavenumber)
    ds = SpectroscopyData._build_ds(SHIFT_PER_CM * 100.0, data, attrs={"technique": "raman", "data_type": "counts"})
    raman_map = SpectroscopyData(ds=ds.assign_coords(y=[0, 1], x=[0, 1]))
    assert int(raman_map.find_spikes().sum()) == 2


def test_despike_is_recorded_and_replayable():
    spectrum = RamanData.from_arrays(SHIFT_PER_CM, with_spikes(noisy_baseline(), {100: 1, 500: 3}),
                                     excitation_wavelength_nm=785.0, data_type="counts")
    cleaned = spectrum.despike(threshold=7.0)
    assert not cleaned.find_spikes().any()
    step = cleaned.history[-1]
    assert step["step"] == "despike"
    assert step["parameters"] == {"algorithm": "whitaker-hayes", "threshold": 7.0}
    replayed = Pipeline.from_history(cleaned)(spectrum)
    np.testing.assert_array_equal(replayed.values, cleaned.values)
    assert cleaned.excitation_wavelength_nm == 785.0


def test_despike_without_spikes_returns_the_same_object():
    spectrum = RamanData.from_arrays(SHIFT_PER_CM, noisy_baseline(), excitation_wavelength_nm=785.0)
    assert spectrum.despike() is spectrum


def test_anatase_bands_of_a_real_spectrum_survive():
    # the plain algorithm flags the strong anatase bands of this 785 nm spectrum; the default leaves it alone
    spectrum = RamanData.from_renishaw_wdf(RENISHAW / "TiO2_785_1acc_01.wdf")
    assert int(spectrum.find_spikes(max_width=None, max_edge=None).sum()) > 10
    assert not spectrum.find_spikes().any()
