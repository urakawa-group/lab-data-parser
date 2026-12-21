"""BET with the criteria of Rouquerol et al., and the BJH pore size distribution, for an N2 isotherm at 77 K.

Pure functions over plain arrays, in the forms and with the constants a Micromeritics TriStar report states
(0.162 nm² per N2, 0.0015468 cm³ of liquid per cm³ of gas at STP, an adsorbate property factor of 0.953 nm,
the Harkins-Jura thickness curve), so the numbers can be put next to the instrument's report. The same
algorithms run in the browser on the physisorption pages of the group's demo site (methods.js there).

Units: relative pressure x = p/p° (–), amounts adsorbed in cm³ g⁻¹ of gas at STP, widths and radii in nm,
pore volumes in cm³ g⁻¹ of liquid, areas in m² g⁻¹.

References: Brunauer, Emmett and Teller, J. Am. Chem. Soc. 1938; Rouquerol, Llewellyn and Rouquerol,
Stud. Surf. Sci. Catal. 2007; Barrett, Joyner and Halenda, J. Am. Chem. Soc. 1951 (Eq. 8);
Lowell et al., Characterization of Porous Solids and Powders 2010 (Eq. 9.2, Harkins-Jura).
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import Literal

import numpy as np
import numpy.typing as npt
import pandas as pd

logger = logging.getLogger(__name__)

FloatArray = npt.NDArray[np.float64]

STP_TO_LIQUID = 0.0015468
"""cm³ of liquid N2 per cm³ of N2 gas at STP (the TriStar "density conversion factor")."""
ADSORBATE_PROPERTY_FACTOR_NM = 0.953
"""2 γ V_m / (R T) of N2 at 77 K in nm, the TriStar "adsorbate property factor"."""
CROSS_SECTION_NM2 = 0.162
"""Area of one N2 molecule in the monolayer, nm²."""
AREA_PER_CM3_STP = 6.02214076e23 * CROSS_SECTION_NM2 * 1e-18 / 22414.0
"""m² covered by the monolayer of 1 cm³ of gas at STP: 4.3526."""


def film_thickness_harkins_jura(relative_pressure: npt.ArrayLike) -> FloatArray:
    """Statistical thickness of the N2 film on a flat surface, Harkins-Jura form.

    Parameters
    ----------
    relative_pressure : array_like
        x = p/p°, between 0 and 1.

    Returns
    -------
    ndarray of float
        t = [13.99 / (0.034 − log₁₀ x)]^½ Å, in nm.
    """
    x = np.asarray(relative_pressure, dtype=float)
    return np.sqrt(13.99 / (0.034 - np.log10(x))) / 10.0


def kelvin_radius(relative_pressure: npt.ArrayLike, meniscus_factor: float = 2.0) -> FloatArray:
    """Kelvin radius of the core that fills or empties at a relative pressure.

    Parameters
    ----------
    relative_pressure : array_like
        x = p/p°, between 0 and 1.
    meniscus_factor : float, optional
        2 for a hemispherical meniscus (emptying, and what a TriStar report assumes on both branches), 1 for
        a cylindrical one (an open cylinder filling). Default 2.

    Returns
    -------
    ndarray of float
        r_K = (n/2) · 0.953 nm / ln(1/x), in nm.
    """
    x = np.asarray(relative_pressure, dtype=float)
    return meniscus_factor / 2.0 * ADSORBATE_PROPERTY_FACTOR_NM / np.log(1.0 / x)


@dataclass(frozen=True)
class RouquerolCriteria:
    """The two criteria and two checks of Rouquerol et al. for the range of a BET fit.

    Attributes
    ----------
    c_positive : bool
        Criterion 1: the BET constant is positive (a positive intercept).
    rising : bool
        Criterion 2: n(1 − x) rises from point to point over the whole range.
    monolayer_inside : bool
        Check a: the isotherm reaches the monolayer capacity inside the range.
    monolayer_agrees : bool
        Check b: x_m = 1/(√C + 1) lies within 10 % of where the isotherm reaches the monolayer capacity.
    relative_pressure_maximum : float
        Where n(1 − x) of all points is highest: a range that is to pass criterion 2 ends before it.
    relative_pressure_monolayer : float
        Where the isotherm reaches the monolayer capacity (linear between points), NaN if it does not.
    relative_pressure_monolayer_bet : float
        x_m from C, NaN for C ≤ 0.
    """

    c_positive: bool
    rising: bool
    monolayer_inside: bool
    monolayer_agrees: bool
    relative_pressure_maximum: float
    relative_pressure_monolayer: float
    relative_pressure_monolayer_bet: float

    @property
    def all_pass(self) -> bool:
        """All four hold: the range gives a BET area that may be quoted."""
        return self.c_positive and self.rising and self.monolayer_inside and self.monolayer_agrees


@dataclass(frozen=True)
class BETResult:
    """A BET fit over one range of relative pressure, with its Rouquerol criteria.

    Attributes
    ----------
    relative_pressure_range : tuple of float
        The range the points were taken from.
    number_points : int
        Points of the adsorption branch inside it.
    slope, intercept, correlation : float
        The line x/[n(1 − x)] = intercept + slope · x, in g cm⁻³, and its correlation coefficient.
    monolayer_capacity : float
        n_m = 1/(slope + intercept), cm³ g⁻¹ at STP.
    c_constant : float
        C = slope/intercept + 1.
    surface_area : float
        n_m · 4.3526 m² cm⁻³, in m² g⁻¹.
    rouquerol : RouquerolCriteria
        The criteria for this range.
    """

    relative_pressure_range: tuple[float, float]
    number_points: int
    slope: float
    intercept: float
    correlation: float
    monolayer_capacity: float
    c_constant: float
    surface_area: float
    rouquerol: RouquerolCriteria


def _reach(x: FloatArray, n: FloatArray, level: float) -> float:
    """x at which a rising series n first reaches level, linear between points; NaN if it never does."""
    for k in range(1, len(x)):
        if (n[k - 1] - level) * (n[k] - level) <= 0 and n[k] != n[k - 1]:
            return float(x[k - 1] + (x[k] - x[k - 1]) * (level - n[k - 1]) / (n[k] - n[k - 1]))
    return float("nan")


def fit_bet(relative_pressure: npt.ArrayLike, quantity_adsorbed: npt.ArrayLike, low: float, high: float) -> BETResult:
    """Fit the BET equation as a line over one range of the adsorption branch, and test the range.

    Parameters
    ----------
    relative_pressure : array_like
        x of the adsorption branch, ascending.
    quantity_adsorbed : array_like
        n at each x, cm³ g⁻¹ at STP.
    low, high : float
        The range of x, both ends included.

    Returns
    -------
    BETResult
        The line, what it gives, and the Rouquerol criteria.

    Raises
    ------
    ValueError
        If fewer than three points lie in the range, or the arrays differ in length.
    """
    x, n = np.asarray(relative_pressure, dtype=float), np.asarray(quantity_adsorbed, dtype=float)
    if x.shape != n.shape:
        raise ValueError(f"relative_pressure has {x.size} points, quantity_adsorbed {n.size}")
    inside = np.flatnonzero((x >= low - 1e-9) & (x <= high + 1e-9))
    if inside.size < 3:
        raise ValueError(f"{inside.size} points between x = {low} and {high}; a BET line needs at least three")
    # the BET equation as a line: x/[n(1 − x)] = 1/(n_m C) + (C − 1)/(n_m C) · x
    y = x[inside] / (n[inside] * (1.0 - x[inside]))
    slope, intercept = np.polyfit(x[inside], y, 1)
    correlation = float(np.corrcoef(x[inside], y)[0, 1])
    monolayer = 1.0 / (slope + intercept)
    c_constant = slope / intercept + 1.0
    # Rouquerol: n(1 − x) has to rise over the range; n_m has to be reached inside it, near x_m from C
    transform = n * (1.0 - x)
    x_monolayer = _reach(x, n, monolayer)
    x_monolayer_bet = 1.0 / (np.sqrt(c_constant) + 1.0) if c_constant > 0 else float("nan")
    criteria = RouquerolCriteria(
        c_positive=bool(c_constant > 0),
        rising=bool(np.all(np.diff(transform[inside]) > 0)),
        monolayer_inside=bool(np.isfinite(x_monolayer) and x[inside[0]] <= x_monolayer <= x[inside[-1]]),
        monolayer_agrees=bool(np.isfinite(x_monolayer) and np.isfinite(x_monolayer_bet) and abs(x_monolayer_bet / x_monolayer - 1.0) <= 0.1),
        relative_pressure_maximum=float(x[int(np.argmax(transform))]),
        relative_pressure_monolayer=x_monolayer,
        relative_pressure_monolayer_bet=float(x_monolayer_bet),
    )
    return BETResult((float(low), float(high)), int(inside.size), float(slope), float(intercept), correlation,
                     float(monolayer), float(c_constant), float(monolayer * AREA_PER_CM3_STP), criteria)


def single_point_bet(relative_pressure: npt.ArrayLike, quantity_adsorbed: npt.ArrayLike, at: float = 0.30) -> tuple[float, float]:
    """Single-point BET surface area from the adsorption point nearest one relative pressure.

    The BET line is forced through the origin (C taken as infinite), so the monolayer
    capacity is n(1 - x) at that point. This is what many supplier certificates quote.
    It reads lower than the multipoint value, the more so the smaller C is.

    Parameters
    ----------
    relative_pressure : array_like
        x of the adsorption branch.
    quantity_adsorbed : array_like
        n at each x, cm³ g⁻¹ at STP.
    at : float, optional
        The relative pressure aimed at. Default 0.30.

    Returns
    -------
    surface_area : float
        m² g⁻¹.
    relative_pressure_used : float
        The x of the measured point taken.

    Raises
    ------
    ValueError
        If the arrays are empty or differ in length, or `at` is not inside (0, 1).
    """
    x = np.asarray(relative_pressure, dtype=float)
    n = np.asarray(quantity_adsorbed, dtype=float)
    if x.size == 0 or x.shape != n.shape:
        raise ValueError(f"need two arrays of the same, non-zero length, got {x.shape} and {n.shape}")
    if not 0.0 < at < 1.0:
        raise ValueError(f"at must lie inside (0, 1), got {at}")
    # the measured point nearest the aimed pressure, no interpolation
    k = int(np.argmin(np.abs(x - at)))
    return float(n[k] * (1.0 - x[k]) * AREA_PER_CM3_STP), float(x[k])


def scan_bet_ranges(relative_pressure: npt.ArrayLike, quantity_adsorbed: npt.ArrayLike, min_points: int = 4, high_max: float = 0.35) -> list[BETResult]:
    """Every range of consecutive adsorption points that passes all four Rouquerol tests.

    Ranges start and end on measured points, hold at least min_points of them and end at or below high_max.

    Parameters
    ----------
    relative_pressure : array_like
        x of the adsorption branch, ascending.
    quantity_adsorbed : array_like
        n at each x, cm³ g⁻¹ at STP.
    min_points : int, optional
        Fewest points a range may hold. Default 4.
    high_max : float, optional
        Highest x a range may reach. Default 0.35.

    Returns
    -------
    list of BETResult
        The passing ranges, those with the most points first, then the best correlation. Empty if none passes.
    """
    x, n = np.asarray(relative_pressure, dtype=float), np.asarray(quantity_adsorbed, dtype=float)
    candidates = np.flatnonzero((x > 0) & (x <= high_max))
    found: list[BETResult] = []
    for a in range(len(candidates)):
        for b in range(a + min_points - 1, len(candidates)):
            result = fit_bet(x, n, x[candidates[a]], x[candidates[b]])
            if result.rouquerol.all_pass:
                found.append(result)
    return sorted(found, key=lambda r: (-r.number_points, -r.correlation))


@dataclass(frozen=True)
class BJHResult:
    """A BJH pore size distribution.

    Attributes
    ----------
    classes : pandas.DataFrame
        One row per width class, widest first: ``relative_pressure_high``, ``relative_pressure_low`` (the pair
        of points), ``width_high_nm``, ``width_low_nm``, ``width_average_nm``, ``liquid_released_cm3_g`` (what
        left between the two points), ``film_thinning_cm3_g`` (the part of it that is film thinning in classes
        emptied before), ``incremental_pore_volume_cm3_g``, ``cumulative_pore_volume_cm3_g``,
        ``incremental_area_m2_g``, ``cumulative_area_m2_g`` and ``dv_dlogw_cm3_g``.
    pore_volume : float
        Sum over the classes, cm³ g⁻¹.
    area : float
        Sum of the wall areas, m² g⁻¹.
    mode_nm : float
        Average width of the class with the highest dV/dlog w, NaN without classes.
    meniscus : str
        The meniscus assumed.
    """

    classes: pd.DataFrame
    pore_volume: float
    area: float
    mode_nm: float
    meniscus: str


def bjh(relative_pressure: npt.ArrayLike, quantity_adsorbed: npt.ArrayLike, meniscus: Literal["hemispherical", "cylindrical"] = "hemispherical", width_min_nm: float = 1.7, width_max_nm: float = 300.0) -> BJHResult:
    """BJH: the branch walked down from its highest point, one pair of points per width class.

    Between two points x₀ > x₁ the pores whose core equals the Kelvin radius empty. The liquid that leaves is
    their cores plus the thinning of the film in every class emptied before (Barrett, Joyner and Halenda, Eq. 8,
    each class tracked by itself); scaling the cores up by (r/(r − t))² gives the pore volume of the class.

    Parameters
    ----------
    relative_pressure : array_like
        x of the points of one branch, any order. For desorption include the highest point of the
        measurement, where the branch starts.
    quantity_adsorbed : array_like
        n at each x, cm³ g⁻¹ at STP.
    meniscus : {"hemispherical", "cylindrical"}, optional
        Hemispherical (desorption, and what a TriStar report assumes on both branches) or cylindrical (an open
        cylinder filling). Default hemispherical.
    width_min_nm, width_max_nm : float, optional
        Classes narrower than width_min_nm end the walk; classes wider than width_max_nm are dropped from the
        result. Defaults 1.7 and 300 nm, the TriStar defaults.

    Returns
    -------
    BJHResult
        The classes and their sums.

    Raises
    ------
    ValueError
        If the arrays differ in length, hold fewer than two points, or a relative pressure lies outside (0, 1).
    """
    x, n = np.asarray(relative_pressure, dtype=float), np.asarray(quantity_adsorbed, dtype=float)
    if x.shape != n.shape:
        raise ValueError(f"relative_pressure has {x.size} points, quantity_adsorbed {n.size}")
    if x.size < 2:
        raise ValueError("BJH needs at least two points")
    if np.any((x <= 0) | (x >= 1)):
        raise ValueError(f"relative pressures must lie in (0, 1); got {x.min():.4g} to {x.max():.4g}")
    factor = {"hemispherical": 2.0, "cylindrical": 1.0}[meniscus]
    # walk down from the highest pressure; liquid volume and the pore radius r = r_K + t at each point
    order = np.argsort(-x)
    x, volume = x[order], n[order] * STP_TO_LIQUID
    film = film_thickness_harkins_jura(x)
    radius = kelvin_radius(x, factor) + film
    rows: list[dict[str, float]] = []
    emptied: list[tuple[float, float]] = []   # (class radius, class volume) of every class emptied so far
    for i in range(1, x.size):
        if 2.0 * radius[i] < width_min_nm:
            break
        r = 0.5 * (radius[i - 1] + radius[i])
        # the film thins from t[i−1] to t[i] in every class already empty: that liquid is not from this class
        thinning = sum(v / rc**2 * ((rc - film[i]) ** 2 - (rc - film[i - 1]) ** 2) for rc, v in emptied)
        released = volume[i - 1] - volume[i]
        pore_volume = max(0.0, (released - thinning) * r**2 / (r - film[i]) ** 2)
        emptied.append((r, pore_volume))
        rows.append({
            "relative_pressure_high": x[i - 1], "relative_pressure_low": x[i],
            "width_high_nm": 2.0 * radius[i - 1], "width_low_nm": 2.0 * radius[i], "width_average_nm": 2.0 * r,
            "liquid_released_cm3_g": released, "film_thinning_cm3_g": thinning,
            "incremental_pore_volume_cm3_g": pore_volume, "incremental_area_m2_g": 2e3 * pore_volume / r,
            "dv_dlogw_cm3_g": pore_volume / np.log10(radius[i - 1] / radius[i]),
        })
    classes = pd.DataFrame(rows)
    if classes.empty:
        logger.warning("BJH found no class wider than %.3g nm", width_min_nm)
        return BJHResult(classes, 0.0, 0.0, float("nan"), meniscus)
    classes = classes[classes["width_average_nm"] <= width_max_nm].reset_index(drop=True)
    classes["cumulative_pore_volume_cm3_g"] = classes["incremental_pore_volume_cm3_g"].cumsum()
    classes["cumulative_area_m2_g"] = classes["incremental_area_m2_g"].cumsum()
    mode = float(classes.loc[classes["dv_dlogw_cm3_g"].idxmax(), "width_average_nm"]) if len(classes) else float("nan")
    return BJHResult(classes, float(classes["incremental_pore_volume_cm3_g"].sum()), float(classes["incremental_area_m2_g"].sum()), mode, meniscus)
