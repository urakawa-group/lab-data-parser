"""BET with the Rouquerol criteria and BJH, on an exact BET isotherm and on a TriStar report."""
import os

import numpy as np
import pandas as pd
import pytest

from lab_data_parser.physisorption import analysis, tristar

MCM_FILE_PATH = os.path.join(os.path.dirname(__file__), "tristar", "2026-N-353.XLS")
Q3_FILE_PATH = os.path.join(os.path.dirname(__file__), "tristar", "2026-N-457.XLS")


def _bet_isotherm(x: np.ndarray, monolayer: float, c_constant: float) -> np.ndarray:
    """The BET equation itself: the amount adsorbed at x for a given n_m and C."""
    return monolayer * c_constant * x / ((1 - x) * (1 - x + c_constant * x))


def test_fit_bet_recovers_an_exact_bet_isotherm():
    x = np.linspace(0.01, 0.3, 30)
    result = analysis.fit_bet(x, _bet_isotherm(x, 100.0, 80.0), 0.05, 0.15)
    assert result.monolayer_capacity == pytest.approx(100.0, rel=1e-9)
    assert result.c_constant == pytest.approx(80.0, rel=1e-9)
    assert result.surface_area == pytest.approx(100.0 * analysis.AREA_PER_CM3_STP, rel=1e-9)
    assert result.rouquerol.all_pass


def test_fit_bet_range_past_the_maximum_fails_criterion_two():
    """CARiACT Q-3: n(1 − x) peaks near x = 0.20, so a range to 0.30 fails criterion 2 and a scan stops at the peak."""
    ads = tristar.read_export(Q3_FILE_PATH)["data"]["adsorption"]
    result = analysis.fit_bet(ads["relative_pressure"], ads["quantity_adsorbed"], 0.05, 0.30)
    assert not result.rouquerol.rising
    assert result.rouquerol.relative_pressure_maximum == pytest.approx(0.2005, abs=0.001)
    best = analysis.scan_bet_ranges(ads["relative_pressure"], ads["quantity_adsorbed"])[0]
    assert best.relative_pressure_range[1] <= result.rouquerol.relative_pressure_maximum


def test_fit_bet_needs_three_points():
    with pytest.raises(ValueError, match="at least three"):
        analysis.fit_bet([0.1, 0.2, 0.3], [10.0, 12.0, 14.0], 0.15, 0.25)


def test_scan_bet_ranges_returns_only_passing_ranges():
    x = np.linspace(0.01, 0.3, 30)
    found = analysis.scan_bet_ranges(x, _bet_isotherm(x, 100.0, 80.0))
    assert found and all(r.rouquerol.all_pass for r in found)
    assert found[0].number_points >= found[-1].number_points


def test_kelvin_radius_and_film_at_half_pressure():
    # r_K = 0.953 nm / ln 2 for a hemispherical meniscus; Harkins-Jura t = [13.99/(0.034 + log 2)]^½ Å
    assert analysis.kelvin_radius(0.5) == pytest.approx(0.953 / np.log(2))
    assert analysis.kelvin_radius(0.5, 1.0) == pytest.approx(0.5 * 0.953 / np.log(2))
    assert analysis.film_thickness_harkins_jura(0.5) == pytest.approx(np.sqrt(13.99 / (0.034 + np.log10(2))) / 10)


def test_bjh_agrees_with_the_tristar_report_where_both_have_classes():
    """MCM-41: the cumulative volume below the widest class of the report within 5 % of the report's."""
    report = tristar.read_export(MCM_FILE_PATH)
    ads, des = report["data"]["adsorption"], report["data"]["desorption"]
    # the desorption branch starts at the highest point of the measurement
    x = np.r_[ads["relative_pressure"][-1], des["relative_pressure"]]
    n = np.r_[ads["quantity_adsorbed"][-1], des["quantity_adsorbed"]]
    result = analysis.bjh(x, n)
    table = report["meta"]["analyses"]["bjh_desorption"]["report"]["table"]
    instrument = pd.DataFrame(table["rows"], columns=table["columns"])
    widest = instrument["Average Width (nm)"].astype(float).max()
    ours = result.classes.loc[result.classes["width_average_nm"] <= widest, "incremental_pore_volume_cm3_g"].sum()
    assert ours == pytest.approx(instrument["Cumulative Pore Volume (cm\u00b3/g)"].astype(float).max(), rel=0.05)
    assert result.mode_nm == pytest.approx(2.15, abs=0.1)


def test_bjh_rejects_pressures_outside_zero_one():
    with pytest.raises(ValueError, match=r"\(0, 1\)"):
        analysis.bjh([0.5, 1.0], [10.0, 20.0])


def test_single_point_bet_below_multipoint_for_finite_c() -> None:
    """On an exact BET isotherm the single point at 0.30 reads below the multipoint fit, by the closed form."""
    x = np.linspace(0.05, 0.30, 11)
    n_m, c = 100.0, 50.0
    n = n_m * c * x / ((1 - x) * (1 + (c - 1) * x))
    area, used = analysis.single_point_bet(x, n)
    multipoint = analysis.fit_bet(x, n, 0.05, 0.30).surface_area
    assert used == pytest.approx(0.30)
    assert area < multipoint
    # single point: n(1 - x) at x = 0.3, from the BET equation n_m C x / (1 + (C - 1) x)
    expected = n_m * c * 0.3 / (1 + (c - 1) * 0.3) * analysis.AREA_PER_CM3_STP
    assert area == pytest.approx(expected)


def test_single_point_bet_rejects_bad_input() -> None:
    with pytest.raises(ValueError):
        analysis.single_point_bet([], [])
    with pytest.raises(ValueError):
        analysis.single_point_bet([0.3], [10.0], at=1.0)
