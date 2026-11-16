"""Calibration of GC responses: curves per species and detector, fitted, stored and applied.

A :class:`Calibration` is one particular choice made on a campaign of
standards (:mod:`lab_data_parser.chromatography.standards`): which standards
and injections, which curve model. It is kept as TOML with the data,
``calibration_<date>.toml``. The file may hold the recipe (settings and levels,
so :meth:`Calibration.fit` can rebuild it from the standards), the curves
(coefficients, so it can be applied without the measurements), or both.

Curve models follow the OpenLab CDS Data Analysis Reference Guide (ch. 5):
linear or quadratic, origin ignored, included or forced, weighting by
1/amount, 1/amount^2, 1/response or 1/response^2, and either amount per
response or response per amount on the y axis.
"""

from __future__ import annotations

import logging
import tomllib
from pathlib import Path
from typing import Any, Literal, Mapping, Optional, Sequence, Union

import numpy as np
import numpy.typing as npt
import pandas as pd
import tomli_w
from pydantic import BaseModel, ConfigDict, Field, model_validator

from lab_data_parser.chromatography.standards import CalibrationStandards

logger = logging.getLogger(__name__)

Model = Literal["linear", "quadratic"]
Origin = Literal["ignore", "include", "force"]
Weighting = Literal["none", "1/amount", "1/amount^2", "1/response", "1/response^2"]
Direction = Literal["amount_per_response", "response_per_amount"]
Points = Literal["all", "mean", "last"]

_DEGREE: dict[str, int] = {"linear": 1, "quadratic": 2}


def curve_key(detector: str, species: str) -> str:
    """Return the key of a curve, ``"<detector>/<species>"``."""
    return f"{detector}/{species}"


class FitSettings(BaseModel):
    """How a curve is fitted."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    quantity: Literal["area", "height"] = "area"
    model: Model = "linear"
    origin: Origin = "ignore"
    weighting: Weighting = "none"
    direction: Direction = "amount_per_response"
    points: Points = "all"


class Level(BaseModel):
    """What one standard contributes to a calibration."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    injections: Optional[list[int]] = None  # 1-based positions in time order (= Rep numbers); None: all
    amounts: dict[str, float] = Field(default_factory=dict)  # overrides of the standard's composition
    level: Optional[Union[int, str]] = None  # the vendor's level number, informational
    notes: str = ""


class Curve(BaseModel):
    """One calibration curve: amount of one species on one detector as a function of its response."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    species: str
    detector: str
    model: Model
    origin: Origin
    direction: Direction
    coefficients: list[float]  # polynomial, lowest order first; in ``direction``
    quantity: str = "area"
    amount_unit: str = ""
    response_unit: str = ""
    source: Literal["fit", "manual", "vendor"] = "fit"
    weighting: Weighting = "none"
    points: Optional[Points] = None
    n_points: Optional[int] = None
    r_squared: Optional[float] = None
    response_factor_rsd_percent: Optional[float] = None
    point_standards: list[str] = Field(default_factory=list)
    point_injections: list[int] = Field(default_factory=list)
    point_amounts: list[float] = Field(default_factory=list)
    point_responses: list[float] = Field(default_factory=list)
    notes: str = ""

    @model_validator(mode="after")
    def _check(self) -> "Curve":
        if len(self.coefficients) != _DEGREE[self.model] + 1:
            raise ValueError(f"Curve {self.key}: {self.model} needs {_DEGREE[self.model] + 1} coefficients")
        return self

    @property
    def key(self) -> str:
        """``"<detector>/<species>"``."""
        return curve_key(self.detector, self.species)

    def get_amount(self, response: npt.ArrayLike) -> npt.NDArray:
        """Return the amount for a response.

        Parameters
        ----------
        response : array-like
            Responses in ``response_unit``.

        Returns
        -------
        numpy.ndarray
            Amounts in ``amount_unit``; NaN where a quadratic response per
            amount has no real solution.
        """
        response = np.asarray(response, dtype=float)
        coefficients = self.coefficients
        if self.direction == "amount_per_response":
            return np.polynomial.polynomial.polyval(response, coefficients)
        if self.model == "linear":
            return (response - coefficients[0]) / coefficients[1]
        constant, linear, quadratic = coefficients
        discriminant = linear**2 - 4.0 * quadratic * (constant - response)
        with np.errstate(invalid="ignore"):
            return (-linear + np.sqrt(np.where(discriminant >= 0, discriminant, np.nan))) / (2.0 * quadratic)

    def get_response(self, amount: npt.ArrayLike) -> npt.NDArray:
        """Return the response for an amount (the inverse of :meth:`get_amount`).

        Parameters
        ----------
        amount : array-like
            Amounts in ``amount_unit``.

        Returns
        -------
        numpy.ndarray
            Responses in ``response_unit``.
        """
        amount = np.asarray(amount, dtype=float)
        if self.direction == "response_per_amount":
            return np.polynomial.polynomial.polyval(amount, self.coefficients)
        if self.model == "linear":
            return (amount - self.coefficients[0]) / self.coefficients[1]
        constant, linear, quadratic = self.coefficients
        discriminant = linear**2 - 4.0 * quadratic * (constant - amount)
        with np.errstate(invalid="ignore"):
            return (-linear + np.sqrt(np.where(discriminant >= 0, discriminant, np.nan))) / (2.0 * quadratic)


def _weights(weighting: str, amount: npt.NDArray, response: npt.NDArray) -> npt.NDArray:
    if weighting == "none":
        return np.ones_like(amount)
    base = amount if "amount" in weighting else response
    power = 2.0 if weighting.endswith("^2") else 1.0
    weights = (np.min(np.abs(base)) / np.abs(base)) ** power  # normalised so the largest weight is 1
    return weights


def fit_curve(amount: npt.ArrayLike, response: npt.ArrayLike, settings: FitSettings) -> tuple[list[float], float, float]:
    """Fit one calibration curve by weighted least squares.

    Parameters
    ----------
    amount, response : array-like
        The calibration points.
    settings : FitSettings
        Model, origin handling, weighting and direction.

    Returns
    -------
    coefficients : list[float]
        Lowest order first, in ``settings.direction``; the constant is 0 with
        a forced origin.
    r_squared : float
        Coefficient of determination of the fitted axis (NaN for one point).
    response_factor_rsd_percent : float
        Relative standard deviation of y/x over the points (NaN for one point).

    Raises
    ------
    ValueError
        If there are fewer distinct amounts than the model has coefficients.
    """
    amount = np.asarray(amount, dtype=float)
    response = np.asarray(response, dtype=float)
    x, y = (response, amount) if settings.direction == "amount_per_response" else (amount, response)
    weights = _weights(settings.weighting, amount, response)
    degree = _DEGREE[settings.model]
    powers = list(range(1 if settings.origin == "force" else 0, degree + 1))
    fit_x, fit_y, fit_w = x, y, weights
    if settings.origin == "include":
        fit_x, fit_y, fit_w = np.append(x, 0.0), np.append(y, 0.0), np.append(weights, weights.mean())
    levels = len(np.unique(amount)) + (1 if settings.origin == "include" else 0)
    if levels < len(powers):
        raise ValueError(f"{levels} distinct amounts for {len(powers)} coefficients ({settings.model}, origin "
                         f"{settings.origin}); repeats of one amount do not fix a slope")
    design = np.vander(fit_x, degree + 1, increasing=True)[:, powers]
    root = np.sqrt(fit_w)
    solution, *_ = np.linalg.lstsq(design * root[:, None], fit_y * root, rcond=None)
    coefficients = np.zeros(degree + 1)
    coefficients[powers] = solution
    predicted = np.polynomial.polynomial.polyval(x, coefficients)
    spread = np.sum((y - y.mean()) ** 2)
    r_squared = float(1.0 - np.sum((y - predicted) ** 2) / spread) if len(x) > 1 and spread > 0 else float("nan")
    ratio = y / x
    rsd = float(100.0 * ratio.std(ddof=1) / ratio.mean()) if len(x) > 1 else float("nan")
    return coefficients.tolist(), r_squared, rsd


class Calibration(BaseModel):
    """One calibration: its recipe (settings and levels) and/or its curves."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    id: str
    settings: FitSettings = Field(default_factory=FitSettings)
    overrides: dict[str, FitSettings] = Field(default_factory=dict)  # per curve key
    levels: dict[str, Level] = Field(default_factory=dict)
    standards: Optional[Path] = None
    integration: Optional[Path] = None  # an IntegrationRecipe TOML; None: the vendor's integration
    curves: dict[str, Curve] = Field(default_factory=dict)
    species_convention: Optional[str] = None
    info: dict[str, Any] = Field(default_factory=dict)

    def __repr__(self) -> str:
        return f"Calibration(id={self.id!r}, curves={len(self.curves)}, levels={list(self.levels)})"

    __str__ = __repr__

    # ----------------------------------------------------------------
    # TOML
    # ----------------------------------------------------------------

    @classmethod
    def from_toml(cls, path: Union[str, Path]) -> "Calibration":
        """Read a calibration file.

        Layout::

            [calibration]
            id = "2026-02-17"
            standards = "standards.toml"      # optional, relative to this file
            integration = "integration_<id>.toml"   # optional: our integration; absent: the vendor's
            quantity = "area"                 # the fit settings, all optional (FitSettings)
            model = "linear"
            origin = "force"
            weighting = "none"
            direction = "amount_per_response"
            points = "last"
            ...                               # any other key is kept in ``info``

            [overrides."<detector>/<species>"]   # optional, settings for one curve
            model = "quadratic"

            [levels.<standard id>]            # optional; none: every standard, every injection
            injections = [5, 6, 7]            # 1-based, time order; "last" takes the last listed
            amounts = { <species> = <amount> }   # optional overrides of the composition
            level = 1                         # optional, informational

            [curves."<detector>/<species>"]   # optional, the result (Curve)
            model = "linear"
            coefficients = [0.0, 1.2e-3]
            ...

        Parameters
        ----------
        path : str or Path
            The TOML file.

        Returns
        -------
        Calibration
            ``standards`` resolved to an absolute path.
        """
        path = Path(path)
        with path.open("rb") as handle:
            content = tomllib.load(handle)
        header = dict(content.get("calibration", {}))
        settings_keys = set(FitSettings.model_fields)
        settings = FitSettings(**{key: header.pop(key) for key in list(header) if key in settings_keys})
        standards = header.pop("standards", None)
        integration = header.pop("integration", None)
        return cls(
            id=header.pop("id", path.stem),
            settings=settings,
            overrides={key: settings.model_copy(update=value) for key, value in content.get("overrides", {}).items()},
            levels={key: Level(**value) for key, value in content.get("levels", {}).items()},
            standards=(path.parent / standards).resolve() if standards else None,
            integration=(path.parent / integration).resolve() if integration else None,
            curves={key: Curve(**value) for key, value in content.get("curves", {}).items()},
            species_convention=header.pop("species_convention", None),
            info=header,
        )

    def to_toml(self, path: Union[str, Path]) -> None:
        """Write the calibration as TOML, the layout :meth:`from_toml` reads.

        Parameters
        ----------
        path : str or Path
            Target file; ``standards`` is written relative to its folder when possible.
        """
        path = Path(path)
        header: dict[str, Any] = {"id": self.id}
        for key in ("standards", "integration"):
            value = getattr(self, key)
            if value is not None:
                try:
                    header[key] = value.relative_to(path.parent.resolve()).as_posix()
                except ValueError:
                    header[key] = value.as_posix()
        if self.species_convention is not None:
            header["species_convention"] = self.species_convention
        header.update(self.settings.model_dump())
        header.update(self.info)
        content: dict[str, Any] = {"calibration": header}
        if self.overrides:
            content["overrides"] = {
                key: {name: value for name, value in settings.model_dump().items() if value != getattr(self.settings, name)}
                for key, settings in self.overrides.items()
            }
        if self.levels:
            content["levels"] = {key: level.model_dump(exclude_none=True, exclude_defaults=True) for key, level in self.levels.items()}
        if self.curves:
            content["curves"] = {key: _drop_none(curve.model_dump()) for key, curve in self.curves.items()}
        with path.open("wb") as handle:
            tomli_w.dump(content, handle)

    # ----------------------------------------------------------------
    # Fitting
    # ----------------------------------------------------------------

    def get_settings(self, detector: str, species: str) -> FitSettings:
        """Return the fit settings of one curve (its override, else the calibration's)."""
        return self.overrides.get(curve_key(detector, species), self.settings)

    def select_points(self, responses: pd.DataFrame) -> pd.DataFrame:
        """Return the calibration points the recipe takes from a response table.

        Parameters
        ----------
        responses : pandas.DataFrame
            Output of :meth:`CalibrationStandards.response_table`.

        Returns
        -------
        pandas.DataFrame
            The rows of the selected standards and injections, ``amount``
            replaced by the level's overrides, plus ``order`` (position in the
            level's injection list). Rows with a non-finite or zero response
            are dropped with a warning.

        Raises
        ------
        ValueError
            If a level names a standard or an injection the table does not have.
        """
        if not self.levels:
            selected = responses.assign(order=responses["injection"])
        else:
            parts = []
            for standard, level in self.levels.items():
                rows = responses[responses["standard"] == standard]
                if rows.empty:
                    raise ValueError(f"Level '{standard}': no responses of this standard")
                if level.injections is None:
                    rows = rows.assign(order=rows["injection"])
                else:
                    available = set(rows["injection"] + 1)
                    absent = sorted(set(level.injections) - available)
                    if absent:
                        raise ValueError(f"Level '{standard}': injections {absent} not measured")
                    order = {injection - 1: position for position, injection in enumerate(level.injections)}
                    rows = rows[rows["injection"].isin(list(order))].assign(order=lambda frame: frame["injection"].map(order))
                for species, amount in level.amounts.items():
                    rows = rows.assign(amount=rows["amount"].where(rows["species"] != species, amount))
                parts.append(rows)
            selected = pd.concat(parts, ignore_index=True)
        bad = ~np.isfinite(selected["response"]) | (selected["response"] == 0)
        if bad.any():
            dropped = selected.loc[bad, ["standard", "injection", "detector", "species"]].to_dict("records")
            logger.warning(f"Calibration '{self.id}': {len(dropped)} points without a response dropped: {dropped}")
        return selected[~bad].reset_index(drop=True)

    def fit(self, responses: Optional[pd.DataFrame] = None, standards: Optional[CalibrationStandards] = None,
            keys: Optional[Sequence[str]] = None) -> "Calibration":
        """Return a new calibration with its curves fitted to the recipe.

        Parameters
        ----------
        responses : pandas.DataFrame, optional
            A response table. ``None`` (default) builds it from the standards,
            integrated with ``integration`` if the calibration names one.
        standards : CalibrationStandards, optional
            Overrides the ``standards`` file of the calibration.
        keys : sequence of str, optional
            Only these curves (``"<detector>/<species>"``); default all.

        Returns
        -------
        Calibration
            Same recipe, curves replaced by the fitted ones.

        Raises
        ------
        ValueError
            If neither responses nor standards are available. A curve with too
            few distinct amounts for its model is left out with a warning.
        """
        if responses is None:
            if standards is None:
                if self.standards is None:
                    raise ValueError(f"Calibration '{self.id}' names no standards and none were given")
                standards = CalibrationStandards.from_toml(self.standards)
            data = standards.load_all()
            if self.integration is not None:
                from lab_data_parser.chromatography.integration import IntegrationRecipe

                recipe = IntegrationRecipe.from_toml(self.integration)
                data = {key: recipe.apply(measurement) for key, measurement in data.items()}
            responses = standards.response_table(data, quantity=self.settings.quantity)
        points = self.select_points(responses)
        curves: dict[str, Curve] = {}
        for (detector, species), group in points.groupby(["detector", "species"], sort=False):
            key = curve_key(detector, species)
            if keys is not None and key not in keys:
                continue
            settings = self.get_settings(detector, species)
            if settings.points == "mean":
                group = group.groupby("standard", sort=False).agg(
                    amount=("amount", "first"), response=("response", "mean"), injection=("injection", "max"),
                    amount_unit=("amount_unit", "first"), response_unit=("response_unit", "first"),
                ).reset_index()
            elif settings.points == "last":
                last = group.sort_values("order").groupby("standard", sort=False).tail(1).index
                group = group.loc[sorted(last)]  # keep the order of the levels
            try:
                coefficients, r_squared, rsd = fit_curve(group["amount"], group["response"], settings)
            except ValueError as error:
                logger.warning(f"Calibration '{self.id}', curve {key}: not fitted, {error}")
                continue
            curves[key] = Curve(
                species=species, detector=detector, model=settings.model, origin=settings.origin,
                direction=settings.direction, coefficients=coefficients, quantity=settings.quantity,
                amount_unit=str(group["amount_unit"].iloc[0]), response_unit=str(group["response_unit"].iloc[0]),
                source="fit", weighting=settings.weighting, points=settings.points, n_points=len(group),
                r_squared=r_squared, response_factor_rsd_percent=rsd,
                point_standards=group["standard"].astype(str).tolist(),
                point_injections=(group["injection"].astype(int) + 1).tolist(),
                point_amounts=group["amount"].astype(float).tolist(),
                point_responses=group["response"].astype(float).tolist(),
            )
        convention = self.species_convention
        if convention is None and standards is not None and standards.species_convention is not None:
            convention = standards.species_convention.name
        return self.model_copy(update={"curves": curves, "species_convention": convention})

    # ----------------------------------------------------------------
    # Using the curves
    # ----------------------------------------------------------------

    def get_curve(self, species: str, detector: str) -> Curve:
        """Return the curve of one species on one detector.

        Raises
        ------
        KeyError
            If there is none.
        """
        return self.curves[curve_key(detector, species)]

    def get_amount(self, response: npt.ArrayLike, species: str, detector: str) -> npt.NDArray:
        """Return the amount of a species for a response on a detector."""
        return self.get_curve(species, detector).get_amount(response)

    def curves_table(self) -> pd.DataFrame:
        """Return one row per curve: model, coefficients and fit statistics.

        Returns
        -------
        pandas.DataFrame
            Indexed by curve key.
        """
        rows = []
        for key, curve in self.curves.items():
            row = curve.model_dump(exclude={"coefficients", "point_standards", "point_injections",
                                            "point_amounts", "point_responses"})
            row.update({f"c{power}": value for power, value in enumerate(curve.coefficients)})
            rows.append(dict(key=key, **row))
        return pd.DataFrame(rows).set_index("key") if rows else pd.DataFrame()


def _drop_none(record: Mapping[str, Any]) -> dict[str, Any]:
    return {key: value for key, value in record.items()
            if value is not None and value != [] and value != "" and not (isinstance(value, float) and np.isnan(value))}
