"""Peak integration (lab_data_parser.chromatography.integration)."""

from pathlib import Path

import numpy as np
import pytest

from lab_data_parser import kernels
from lab_data_parser.chromatography import GCData, integrate_peak, reintegrate_peaks

RESULT_SET = Path(__file__).parent / "agilent" / "ezchrom-test-data" / "2025-05-15 16-10-24 (GMT +02-00).rslt"

TIME = np.arange(0.0, 120.0, 0.05)
BASELINE = 2.0 + 0.01 * TIME
FWHM = 3.0
AREA = FWHM * 1.0 * np.sqrt(np.pi / (4 * np.log(2)))  # area of a Gaussian of height 1


def test_gaussian_on_a_sloped_baseline():
    values = BASELINE + kernels.gaussian(TIME, 60.0, FWHM, 1.0)
    result = integrate_peak(TIME, values, 45.0, 75.0, (45.0, BASELINE[900]), (75.0, BASELINE[1500]))
    assert result.area == pytest.approx(AREA, rel=1e-6)
    assert result.height == pytest.approx(1.0, rel=1e-6) and result.retention_time == pytest.approx(60.0)
    assert result.polarity == 1


def test_negative_peak_reports_its_magnitude():
    values = BASELINE - kernels.gaussian(TIME, 60.0, FWHM, 1.0)
    result = integrate_peak(TIME, values, 45.0, 75.0, (45.0, BASELINE[900]), (75.0, BASELINE[1500]))
    assert result.area == pytest.approx(AREA, rel=1e-6) and result.height == pytest.approx(1.0, rel=1e-6)
    assert result.polarity == -1


def test_rectangle_rule_and_missing_baseline():
    values = BASELINE + kernels.gaussian(TIME, 60.0, FWHM, 1.0)
    result = integrate_peak(TIME, values, 45.0, 75.0, (45.0, BASELINE[900]), (75.0, BASELINE[1500]), rule="rectangle")
    assert result.area == pytest.approx(AREA, rel=1e-4)
    assert np.isnan(integrate_peak(TIME, values, 45.0, 75.0, (45.0, np.nan), (75.0, 1.0)).area)
    assert np.isnan(integrate_peak(TIME, values, 200.0, 210.0, (200.0, 0.0), (210.0, 0.0)).area)


def test_vendor_integration_is_reproduced():
    data = GCData.from_ezchrom_rslt(RESULT_SET)
    table = reintegrate_peaks(data)
    assert len(table) == len(data.get_peaks())
    found = table.dropna(subset=["area_reintegrated"])
    found = found[found["area"] > 0]
    assert (found["area_deviation"].abs() < 1e-2).all()
    assert found["area_deviation"].abs().median() < 1e-3  # 6 peaks here; 776 peaks of the Box 2 standards: median 1e-6


# ---------------------------------------------------------------- own integration

from lab_data_parser.chromatography import (  # noqa: E402
    IntegrationEvent, IntegrationMethod, IntegrationRecipe, IntegrationSettings, compare_peaks, estimate_noise, find_peaks,
    identify_peaks,
)
from lab_data_parser.chromatography.agilent import ezchrom  # noqa: E402

RNG = np.random.default_rng(1)
LONG = np.arange(0.0, 900.0, 0.05)
NOISE = 0.01


def trace(*peaks, slope=0.0005, spikes=()):
    values = 1.0 + slope * LONG + RNG.normal(0.0, NOISE, LONG.size)
    for center, fwhm, height in peaks:
        values += kernels.gaussian(LONG, center, fwhm, height)
    for center in spikes:
        values += kernels.gaussian(LONG, center, 0.3, 5.0)
    return values


def area(fwhm, height):
    return abs(height) * fwhm * np.sqrt(np.pi / (4 * np.log(2)))


def test_noise_estimate():
    assert estimate_noise(trace()) == pytest.approx(NOISE, rel=0.1)


def test_separated_peaks_of_both_polarities():
    values = trace((200.0, 10.0, 50.0), (450.0, 12.0, -20.0), (700.0, 8.0, 2.0))
    peaks = find_peaks(LONG, values)
    assert peaks["polarity"].tolist() == [1, -1, 1]
    assert peaks["retention_time"].to_numpy() == pytest.approx([200.0, 450.0, 700.0], abs=0.5)  # apex of the raw, noisy trace
    expected = [area(10.0, 50.0), area(12.0, 20.0), area(8.0, 2.0)]
    assert peaks["area"].to_numpy() == pytest.approx(expected, rel=0.02)
    assert set(peaks["start_kind"]) == {"level"}


def test_fused_peaks_share_a_baseline():
    peaks = find_peaks(LONG, trace((300.0, 10.0, 40.0), (315.0, 10.0, 30.0)))
    assert len(peaks) == 2
    assert peaks["end_kind"].iloc[0] == "valley" and peaks["start_kind"].iloc[1] == "valley"
    assert peaks["baseline_start_time"].nunique() == 1 and peaks["baseline_end_time"].nunique() == 1
    assert peaks["area"].sum() == pytest.approx(area(10.0, 40.0) + area(10.0, 30.0), rel=0.02)


def test_spikes_wander_and_time_range_are_ignored():
    values = trace((400.0, 10.0, 30.0), (650.0, 300.0, 3.0), spikes=(100.0,))
    peaks = find_peaks(LONG, values)
    assert peaks["retention_time"].to_numpy() == pytest.approx([400.0], abs=0.2)
    assert find_peaks(LONG, values, IntegrationSettings(time_range=(500.0, 900.0))).empty
    assert find_peaks(LONG, values, IntegrationSettings(polarity="negative")).empty


def test_integrate_and_compare_with_the_vendor():
    data = GCData.from_ezchrom_rslt(RESULT_SET)
    own = data.integrate({"tcd": IntegrationSettings(time_range=(240.0, 960.0))})
    assert own.ds.attrs["analysis_source"] == "lab_data_parser integration"
    assert "integration_method" in own.ds.attrs and own.history[-1]["step"].endswith("integrate")
    assert "amount" not in own.ds and data.get_peaks().shape[0] > 0  # the vendor's analysis stays on data
    table = compare_peaks(data, own)
    assert {"area_deviation", "start_shift", "end_shift"} <= set(table.columns)
    co2 = table[(table["detector"] == "tcd") & (table["species"] == "CO2")]
    assert co2["area_deviation"].abs().iloc[0] < 0.01


# ---------------------------------------------------------------- events

def method(*events, **settings):
    return IntegrationMethod(settings=IntegrationSettings(**settings), events=[IntegrationEvent(**event) for event in events])


THREE = trace((200.0, 10.0, 50.0), (450.0, 12.0, -20.0), (700.0, 8.0, 2.0))
PAIR = trace((300.0, 10.0, 40.0), (315.0, 10.0, 30.0))


def test_integration_off_and_settings_windows():
    off = find_peaks(LONG, THREE, method(dict(kind="integration_off", start=400.0, end=500.0)))
    assert off["retention_time"].to_numpy() == pytest.approx([200.0, 700.0], abs=0.5)
    strict = find_peaks(LONG, THREE, method(dict(kind="settings", start=600.0, end=800.0, settings={"height_sigma": 500.0})))
    assert len(strict) == 2  # the small peak at 700 s is below 500 noise units
    positive = find_peaks(LONG, THREE, method(dict(kind="settings", start=400.0, end=500.0, settings={"polarity": "both"}),
                                              polarity="positive"))
    assert positive["polarity"].tolist() == [1, -1, 1]
    assert len(find_peaks(LONG, THREE, method(polarity="positive"))) == 2
    assert len(find_peaks(LONG, THREE, method(min_area=area(8.0, 2.0) * 1.5))) == 2


def test_integration_off_stops_a_limit():
    peaks = find_peaks(LONG, THREE, method(dict(kind="integration_off", start=205.0, end=260.0)))
    first = peaks.iloc[0]
    assert first["end_kind"] == "edge" and first["end_time"] < 205.0


def test_baseline_events():
    horizontal = find_peaks(LONG, THREE, method(dict(kind="horizontal_baseline", start=100.0, end=300.0)))
    assert horizontal["baseline_start_value"].iloc[0] == horizontal["baseline_end_value"].iloc[0]
    assert horizontal["baseline_kind"].iloc[0] == "horizontal baseline"
    valley = find_peaks(LONG, PAIR, method(dict(kind="valley_to_valley", start=250.0, end=350.0)))
    assert valley["baseline_kind"].tolist() == ["valley to valley"] * 2
    assert valley["baseline_end_time"].iloc[0] == valley["end_time"].iloc[0]
    reset = find_peaks(LONG, PAIR, method(dict(kind="reset_baseline", start=308.0)))
    assert reset["baseline_kind"].tolist() == ["straight", "straight"]
    manual = find_peaks(LONG, THREE, method(dict(kind="manual_baseline", start=170.0, end=230.0)))
    assert manual["baseline_start_time"].iloc[0] == pytest.approx(170.0, abs=0.05)


def test_tangent_skim_keeps_the_cluster_area():
    rider = trace((300.0, 12.0, 60.0), (325.0, 6.0, 5.0))
    drop = find_peaks(LONG, rider)
    skim = find_peaks(LONG, rider, method(dict(kind="tangent_skim", start=250.0, end=400.0)))
    assert skim["baseline_kind"].tolist() == ["drop line", "tangent skim"]
    assert skim["area"].iloc[1] < drop["area"].iloc[1]
    assert skim["area"].sum() == pytest.approx(drop["area"].sum(), rel=1e-6)


def test_peak_events():
    merged = find_peaks(LONG, PAIR, method(dict(kind="disable_end_of_peak", start=250.0, end=350.0)))
    assert len(merged) == 1 and merged["area"].iloc[0] == pytest.approx(area(10.0, 40.0) + area(10.0, 30.0), rel=0.02)
    split = find_peaks(LONG, trace((400.0, 10.0, 40.0)), method(dict(kind="split_peak", start=405.0)))
    assert len(split) == 2 and split["end_time"].iloc[0] == pytest.approx(405.0, abs=0.05)
    forced = find_peaks(LONG, THREE, method(dict(kind="force_peak_end", start=215.0)))
    assert forced["end_time"].iloc[0] == pytest.approx(215.0, abs=0.05) and forced["end_kind"].iloc[0] == "forced"
    elsewhere = find_peaks(LONG, THREE, method(dict(kind="force_peak_end", start=300.0)))  # no peak runs at 300 s
    assert "forced" not in set(elsewhere["end_kind"])
    manual = find_peaks(LONG, THREE, method(dict(kind="manual_peak", start=650.0, end=750.0)))
    assert manual["start_time"].iloc[-1] == pytest.approx(650.0, abs=0.05) and "manual_peak" in manual["events"].iloc[-1]


def test_events_are_checked():
    with pytest.raises(ValueError, match="needs an end"):
        IntegrationEvent(kind="integration_off", start=10.0)
    with pytest.raises(ValueError, match="Unknown settings"):
        IntegrationEvent(kind="settings", start=0.0, end=1.0, settings={"treshold": 1})
    with pytest.raises(ValueError, match="takes no settings"):
        IntegrationEvent(kind="split_peak", start=0.0, settings={"height_sigma": 1})


# ---------------------------------------------------------------- identification and recipe

def test_identify_peaks():
    peaks = find_peaks(LONG, THREE).assign(injection=0, detector="tcd")
    named = identify_peaks(peaks, {"tcd": {"A": (190.0, 210.0), "B": (440.0, 460.0)}})
    assert named["species"].tolist() == ["A", "B", ""]
    with pytest.raises(ValueError, match="overlap"):
        identify_peaks(peaks, {"tcd": {"A": (190.0, 300.0), "B": (250.0, 460.0)}})


def test_recipe_round_trip_and_apply(tmp_path):
    recipe = IntegrationRecipe(
        id="test",
        methods={"tcd": method(dict(kind="integration_off", start=0.0, end=240.0), height_sigma=12.0)},
        windows={"tcd": {"CO2": (300.0, 360.0)}},
        info={"notes": "a test"},
    )
    recipe.to_toml(tmp_path / "integration_test.toml")
    again = IntegrationRecipe.from_toml(tmp_path / "integration_test.toml")
    assert again == recipe  # these times are exact in minutes to 1e-4
    data = GCData.from_ezchrom_rslt(RESULT_SET)
    integrated = again.apply(data)
    assert integrated.ds.attrs["integration_recipe"] == "test"
    assert np.isfinite(integrated.get_amounts(detector="tcd", quantity="area")["CO2"].iloc[0])


def test_methods_from_openlab_events():
    macaml = next(RESULT_SET.glob("*_DA_*.macaml"))
    events = ezchrom.read_integration_events(macaml)
    assert events, "the test method has integration events"
    signal_name, rows = next(iter(events.items()))
    translated, skipped = IntegrationMethod.from_ezchrom_events(rows, area_scale=0.5)
    assert translated.settings.polarity == "positive"
    assert len(translated.events) + len(skipped) == len(rows)
    for row in skipped:
        assert row["reason"]


def test_identify_with_expected_times_resolves_overlaps():
    peaks = find_peaks(LONG, THREE).assign(injection=0, detector="tcd")
    windows = {"tcd": {"A": (0.0, 600.0), "B": (100.0, 800.0)}}  # both windows hold all three peaks
    named = identify_peaks(peaks, windows, centres={"tcd": {"A": 210.0, "B": 690.0}})
    assert named["species"].tolist() == ["A", "", "B"]
    named = identify_peaks(peaks, windows, centres={"tcd": {"A": 210.0, "B": 230.0}})  # A takes 200, B the next nearest
    assert named["species"].tolist() == ["A", "B", ""]


def test_recipe_with_expected_times(tmp_path):
    (tmp_path / "integration_x.toml").write_text(
        '[integration]\nid = "x"\n\n[identification.tcd]\nCO2 = { expected = 5.5, window = 3.0 }\nH2 = [7.0, 8.0]\n',
        encoding="utf-8")
    recipe = IntegrationRecipe.from_toml(tmp_path / "integration_x.toml")
    assert recipe.windows["tcd"]["CO2"] == pytest.approx((150.0, 510.0)) and recipe.centres["tcd"]["CO2"] == 330.0
    assert "H2" not in recipe.centres["tcd"]
    recipe.to_toml(tmp_path / "integration_y.toml")
    assert IntegrationRecipe.from_toml(tmp_path / "integration_y.toml") == recipe


def test_windows_from_an_openlab_peak_table():
    from lab_data_parser.chromatography import windows_from_ezchrom_peak_table

    macaml = next(RESULT_SET.glob("*_DA_*.macaml"))
    table = ezchrom.read_peak_table(macaml)
    signal_name = next(iter(table))
    windows, centres = windows_from_ezchrom_peak_table(table, {"tcd": signal_name})
    assert windows["tcd"] and set(windows["tcd"]) == set(centres["tcd"])
    for species, (start, end) in windows["tcd"].items():
        assert start < centres["tcd"][species] < end


def test_max_extent_cuts_a_slow_tail():
    noise = np.random.default_rng(7).normal(0.0, NOISE, LONG.size)  # own generator: independent of test order
    tailing = 1.0 + noise + kernels.exponentially_modified_gaussian(LONG, 300.0, 8.0, 30.0, 400.0)
    free = find_peaks(LONG, tailing)
    cut = find_peaks(LONG, tailing, method(max_extent_fwhm=2.0))
    assert cut["end_kind"].iloc[0] == "extent" and cut["end_time"].iloc[0] < free["end_time"].iloc[0]
    # measured from the smoothed apex; the reported retention time is the raw apex, on a flat top up to ~1 s away
    assert cut["end_time"].iloc[0] - cut["retention_time"].iloc[0] == pytest.approx(2.0 * cut["fwhm"].iloc[0], abs=1.0)
