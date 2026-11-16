"""Calibration curves: fitting, TOML round trip, application (lab_data_parser.chromatography.calibration)."""

import logging
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from lab_data_parser.chromatography import Calibration, CalibrationStandards, Curve, FitSettings, Level, fit_curve

RESULT_SET = Path(__file__).parent / "agilent" / "ezchrom-test-data" / "2025-05-15 16-10-24 (GMT +02-00).rslt"


def responses(rows):
    """A response table from (standard, injection, detector, species, amount, response) tuples."""
    frame = pd.DataFrame(rows, columns=["standard", "injection", "detector", "species", "amount", "response"])
    return frame.assign(source_file="", amount_unit="%", response_unit="detector unit s", quantity="area",
                        analysis_source="test")


# ---------------------------------------------------------------- fit_curve

def test_forced_origin_is_the_guide_formula():
    # OpenLab reference guide, ch. 5: b = sum(x y w) / sum(x^2 w); the Agilent methanol curve, 2026-02-17
    response, amount = np.array([1872135.0, 3086758.0]), np.array([0.103, 0.2169])
    coefficients, _, _ = fit_curve(amount, response, FitSettings(origin="force"))
    assert coefficients[0] == 0.0
    assert coefficients[1] == pytest.approx(6.61666592612239e-08, rel=1e-12)


@pytest.mark.parametrize("model, truth", [("linear", [0.5, 2.0]), ("quadratic", [0.5, 2.0, 0.1])])
def test_exact_points_give_back_the_polynomial(model, truth):
    response = np.array([1.0, 2.0, 4.0, 7.0])
    amount = np.polynomial.polynomial.polyval(response, truth)
    coefficients, r_squared, _ = fit_curve(amount, response, FitSettings(model=model))
    assert coefficients == pytest.approx(truth) and r_squared == pytest.approx(1.0)


def test_include_origin_adds_a_point_at_zero():
    coefficients, _, _ = fit_curve([1.0, 2.0], [1.0, 2.0], FitSettings(origin="include"))
    assert coefficients == pytest.approx([0.0, 1.0], abs=1e-12)
    coefficients, _, _ = fit_curve([2.0, 3.0], [1.0, 2.0], FitSettings(origin="include"))
    assert coefficients[0] > 0 and coefficients[0] < 1.0  # pulled towards the origin, not through it


def test_weighting_pulls_the_line_to_the_small_amounts():
    amount, response = np.array([1.0, 10.0, 100.0]), np.array([1.0, 10.0, 120.0])
    plain, _, _ = fit_curve(amount, response, FitSettings(direction="response_per_amount"))
    weighted, _, _ = fit_curve(amount, response, FitSettings(direction="response_per_amount", weighting="1/amount^2"))
    assert abs(np.polyval(weighted[::-1], 1.0) - 1.0) < abs(np.polyval(plain[::-1], 1.0) - 1.0)


def test_too_few_distinct_amounts_are_refused():
    with pytest.raises(ValueError, match="distinct amounts"):
        fit_curve([1.0], [1.0], FitSettings())
    with pytest.raises(ValueError, match="distinct amounts"):  # repeats of one level fix no slope
        fit_curve([5.0, 5.0, 5.0], [1.0, 1.1, 0.9], FitSettings())
    coefficients, _, _ = fit_curve([5.0, 5.0], [1.0, 1.0], FitSettings(origin="force"))
    assert coefficients == pytest.approx([0.0, 5.0])


def test_unfittable_curve_is_left_out(caplog):
    with caplog.at_level(logging.WARNING):
        fitted = Calibration(id="t", levels={"a": Level()}).fit(TABLE)  # one level, intercept
    assert "tcd/CO2" not in fitted.curves and "not fitted" in caplog.text


# ---------------------------------------------------------------- Curve

@pytest.mark.parametrize("model, coefficients", [("linear", [0.2, 3.0]), ("quadratic", [0.2, 3.0, 0.05])])
@pytest.mark.parametrize("direction", ["amount_per_response", "response_per_amount"])
def test_amount_and_response_are_inverse(model, coefficients, direction):
    curve = Curve(species="CO2", detector="tcd", model=model, origin="ignore", direction=direction,
                  coefficients=coefficients)
    amount = np.array([0.5, 1.0, 10.0])
    assert curve.get_amount(curve.get_response(amount)) == pytest.approx(amount)


def test_curve_checks_its_coefficients():
    with pytest.raises(ValueError, match="needs 3 coefficients"):
        Curve(species="CO2", detector="tcd", model="quadratic", origin="ignore",
              direction="amount_per_response", coefficients=[0.0, 1.0])


# ---------------------------------------------------------------- recipe

TABLE = responses([
    ("a", 0, "tcd", "CO2", 10.0, 100.0), ("a", 1, "tcd", "CO2", 10.0, 102.0), ("a", 2, "tcd", "CO2", 10.0, 104.0),
    ("b", 0, "tcd", "CO2", 20.0, 200.0), ("b", 1, "tcd", "CO2", 20.0, 0.0),
])


def test_points_last_mean_and_all():
    levels = {"a": Level(injections=[3, 1, 2]), "b": Level(injections=[1])}
    last = Calibration(id="t", settings=FitSettings(points="last", origin="force"), levels=levels).fit(TABLE)
    assert last.curves["tcd/CO2"].point_responses == [102.0, 200.0]  # the last listed injection of a is 2
    mean = Calibration(id="t", settings=FitSettings(points="mean", origin="force"), levels=levels).fit(TABLE)
    assert mean.curves["tcd/CO2"].point_responses == [102.0, 200.0]
    every = Calibration(id="t", settings=FitSettings(points="all", origin="force")).fit(TABLE)
    assert every.curves["tcd/CO2"].n_points == 4  # the zero response of b is dropped


def test_zero_response_is_dropped_with_a_warning(caplog):
    with caplog.at_level(logging.WARNING):
        Calibration(id="t").select_points(TABLE)
    assert "1 points without a response dropped" in caplog.text


def test_level_amounts_override_the_composition():
    calibration = Calibration(id="t", settings=FitSettings(origin="force", points="last"),
                              levels={"a": Level(injections=[1], amounts={"CO2": 5.0})})
    assert calibration.fit(TABLE).curves["tcd/CO2"].coefficients[1] == pytest.approx(0.05)


def test_level_checks():
    with pytest.raises(ValueError, match="not measured"):
        Calibration(id="t", levels={"a": Level(injections=[4])}).select_points(TABLE)
    with pytest.raises(ValueError, match="no responses"):
        Calibration(id="t", levels={"c": Level()}).select_points(TABLE)
    with pytest.raises(ValueError, match="names no standards"):
        Calibration(id="t").fit()


def test_overrides_set_one_curve():
    table = pd.concat([TABLE, responses([("a", 0, "tcd", "H2", 1.0, 1.0), ("b", 0, "tcd", "H2", 2.0, 3.0),
                                         ("c", 0, "tcd", "H2", 3.0, 7.0)])])
    calibration = Calibration(id="t", overrides={"tcd/H2": FitSettings(model="quadratic")}).fit(table)
    assert calibration.curves["tcd/H2"].model == "quadratic" and calibration.curves["tcd/CO2"].model == "linear"


# ---------------------------------------------------------------- TOML and application

STANDARDS = f"""
species_convention = "standard"
[standards.mix]
composition = {{ CO2 = 20.0, H2 = 60.0, N2 = 20.0 }}
measurement = {{ path = "{RESULT_SET.as_posix()}", format = "ezchrom_rslt", injections = 1 }}
"""

RECIPE = """
[calibration]
id = "test"
standards = "standards.toml"
origin = "force"
points = "last"
operator = "someone"

[overrides."tcd/H2"]
weighting = "1/amount"

[levels.mix]
injections = [1]
level = 1
"""


@pytest.fixture
def folder(tmp_path):
    (tmp_path / "standards.toml").write_text(STANDARDS, encoding="utf-8")
    (tmp_path / "calibration_test.toml").write_text(RECIPE, encoding="utf-8")
    return tmp_path


def test_recipe_round_trip(folder):
    calibration = Calibration.from_toml(folder / "calibration_test.toml")
    assert calibration.settings.origin == "force" and calibration.info == {"operator": "someone"}
    assert calibration.overrides["tcd/H2"].weighting == "1/amount" and calibration.overrides["tcd/H2"].origin == "force"
    fitted = calibration.fit()
    assert set(fitted.curves) == {"tcd/CO2", "tcd/H2", "tcd/N2"} and fitted.species_convention == "standard"
    fitted.to_toml(folder / "calibration_out.toml")
    again = Calibration.from_toml(folder / "calibration_out.toml")
    assert again.standards == fitted.standards
    assert again.curves["tcd/CO2"].coefficients == pytest.approx(fitted.curves["tcd/CO2"].coefficients)
    assert again.overrides == fitted.overrides and again.levels == fitted.levels


def test_curves_without_measurements(tmp_path):
    (tmp_path / "calibration_manual.toml").write_text(
        '[calibration]\nid = "manual"\n\n[curves."tcd/CO2"]\nspecies = "CO2"\ndetector = "tcd"\nmodel = "linear"\n'
        'origin = "force"\ndirection = "amount_per_response"\ncoefficients = [0.0, 0.001]\nsource = "manual"\n'
        'amount_unit = "%"\n', encoding="utf-8")
    calibration = Calibration.from_toml(tmp_path / "calibration_manual.toml")
    assert calibration.standards is None
    assert calibration.get_amount(2000.0, "CO2", "tcd") == pytest.approx(2.0)


def test_apply_calibration(folder, caplog):
    standards = CalibrationStandards.from_toml(folder / "standards.toml")
    data = standards.load("mix")
    fitted = Calibration.from_toml(folder / "calibration_test.toml").fit()
    with caplog.at_level(logging.WARNING):
        calibrated = data.apply_calibration(fitted)
    amounts = calibrated.get_amounts(detector="tcd")
    assert amounts["CO2"].iloc[0] == pytest.approx(20.0)  # one point through the origin hits it exactly
    assert np.isnan(amounts["Ar"].iloc[0]) and "no curve for" in caplog.text
    assert calibrated.ds.attrs["amount_calibration"] == "test"
    assert calibrated.history[-1]["step"].endswith("apply_calibration")
    kept = data.apply_calibration(fitted, missing="keep").get_amounts(detector="tcd")
    assert kept["Ar"].iloc[0] == data.get_amounts(detector="tcd")["Ar"].iloc[0]
    assert data.ds.attrs.get("amount_calibration") is None  # the original is untouched


def test_calibration_on_our_integration(folder):
    from lab_data_parser.chromatography import IntegrationRecipe, IntegrationSettings, IntegrationMethod

    IntegrationRecipe(id="own", methods={"tcd": IntegrationMethod(settings=IntegrationSettings())},
                      windows={"tcd": {"CO2": (300.0, 360.0), "H2": (420.0, 500.0), "N2": (640.0, 760.0)}}
                      ).to_toml(folder / "integration_own.toml")
    text = RECIPE.replace('standards = "standards.toml"', 'standards = "standards.toml"\nintegration = "integration_own.toml"')
    (folder / "calibration_own.toml").write_text(text, encoding="utf-8")
    calibration = Calibration.from_toml(folder / "calibration_own.toml")
    assert calibration.integration == (folder / "integration_own.toml").resolve()
    fitted = calibration.fit()
    vendor = Calibration.from_toml(folder / "calibration_test.toml").fit()
    assert "tcd/CO2" in fitted.curves
    assert fitted.curves["tcd/CO2"].coefficients[1] == pytest.approx(vendor.curves["tcd/CO2"].coefficients[1], rel=0.02)
    fitted.to_toml(folder / "calibration_again.toml")
    assert Calibration.from_toml(folder / "calibration_again.toml").integration == calibration.integration
