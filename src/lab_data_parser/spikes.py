"""Spikes: find and replace narrow outliers in a signal over plain arrays.

A spike is a few points that jump away from their neighbours and back, much
narrower than anything the instrument can record as a real feature: a cosmic
ray on a CCD (Raman), an electronic glitch (IR, MS). This module holds the
detection algorithms and the replacement, technique-neutral, on 1-D arrays
sorted along their axis; :meth:`SpectroscopyData.find_spikes` and
:meth:`SpectroscopyData.despike` apply them spectrum by spectrum.

Every algorithm is a function ``f(values, **parameters) -> mask`` returning a
boolean array of the points it takes for spikes, registered by name in
:data:`ALGORITHMS`. A new algorithm is one function and one entry there.

Not to be confused with :meth:`SpectroscopyData.find_spike_scans`, which flags
whole *scans* of a series that jump away in time and drops them; the functions
here repair *points* inside a spectrum.
"""
from __future__ import annotations

from typing import Callable, Optional

import numpy as np
import numpy.typing as npt

__all__ = ["ALGORITHMS", "modified_z_score_difference", "whitaker_hayes", "interpolate_spikes", "find"]


def modified_z_score_difference(values: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """Modified z-score of the first difference, the statistic of Whitaker and Hayes.

    ``z_i = 0.6745 (d_i - median(d)) / MAD(d)`` with ``d_i = y_{i+1} - y_i``,
    where MAD is the median absolute deviation. 0.6745 makes ``z`` a standard
    score for normally distributed differences.

    Parameters
    ----------
    values : array_like
        1-D signal, sorted along its axis, all finite.

    Returns
    -------
    numpy.ndarray of float
        ``z``, one shorter than ``values``; ``z[i]`` belongs to the step from
        point ``i`` to point ``i + 1``. All zero when the MAD is zero.
    """
    difference = np.diff(np.asarray(values, dtype=float))
    median = np.median(difference)
    mad = np.median(np.abs(difference - median))
    if mad == 0:
        return np.zeros_like(difference)
    return 0.6745 * (difference - median) / mad


def whitaker_hayes(
    values: npt.ArrayLike,
    threshold: float = 8.0,
    max_width: Optional[int] = 5,
    max_edge: Optional[int] = 2,
) -> npt.NDArray[np.bool_]:
    """Spikes by the modified z-score of the first difference (Whitaker & Hayes), with a shape test.

    Whitaker and Hayes flag every step whose modified z-score
    (:func:`modified_z_score_difference`) exceeds ``threshold``. On its own
    that also flags strong *narrow bands* of a low-noise spectrum, because the
    MAD of the differences is tiny there (on Renishaw spectra of P25 and of
    sapphire it removed the anatase band at 144 cm^-1 and the sapphire band at
    418 cm^-1). So by default a group of flagged steps is only taken for a
    spike when

    - it rises, then falls (a single jump is a step or the edge of the range),
    - it covers at most ``max_width`` points, and
    - its rise and its fall each take at most ``max_edge`` steps, counting the
      neighbouring steps above ``threshold / 2``. A band builds up over
      several pixels, a spike jumps.

    ``max_width=None`` and ``max_edge=None`` switch the shape test off and give
    the plain algorithm, with the flags mapped onto points correctly: a
    one-point spike at ``k`` gives large steps ``k-1`` and ``k`` and is point
    ``k``. (The snippet in the paper and RamanSPy's ``WhitakerHayes`` map step
    ``i`` onto point ``i``, so they replace point ``k-1`` as well and never the
    last point of a range.)

    Only positive spikes are found (cosmic rays add counts).

    Parameters
    ----------
    values : array_like
        1-D signal, sorted along its axis, all finite.
    threshold : float, optional
        Modified z-score above which a step is flagged (default is ``8.0``,
        the value of the paper and of RamanSPy).
    max_width : int or None, optional
        Widest spike in points (default is ``5``); ``None`` for no limit.
    max_edge : int or None, optional
        Most steps the rise and the fall may each take (default is ``2``);
        ``None`` for no limit.

    Returns
    -------
    numpy.ndarray of bool
        Same length as ``values``, ``True`` at spike points.

    Raises
    ------
    ValueError
        If ``values`` is not 1-D or ``threshold`` is not positive.

    References
    ----------
    Whitaker, D. A. & Hayes, K. (2018). A simple algorithm for despiking Raman
    spectra. Chemometrics and Intelligent Laboratory Systems, 179, 82-84.
    """
    values = np.asarray(values, dtype=float)
    if values.ndim != 1:
        raise ValueError(f"whitaker_hayes takes a 1-D signal, got {values.ndim}-D")
    if threshold <= 0:
        raise ValueError(f"threshold must be positive, got {threshold}")
    mask = np.zeros(values.size, dtype=bool)
    if values.size < 3:
        return mask
    z = modified_z_score_difference(values)
    flagged = np.flatnonzero(np.abs(z) > threshold)
    if flagged.size == 0:
        return mask

    if max_width is None and max_edge is None:
        rises = flagged[z[flagged] > 0]
        falls = flagged[z[flagged] < 0]
        mask[rises + 1] = True
        mask[falls] = True
        # a point is a spike when it is entered by a rise or left by a fall; drop the
        # point before a rise / after a fall, which belongs to the baseline
        return mask

    gap = max_width if max_width is not None else values.size
    half = threshold / 2
    n = z.size
    for group in np.split(flagged, np.flatnonzero(np.diff(flagged) > gap) + 1):
        first, last = int(group[0]), int(group[-1])
        if last == first or z[first] <= 0 or z[last] >= 0:
            continue
        rise_start, fall_end = first, last
        while rise_start > 0 and z[rise_start - 1] > half:
            rise_start -= 1
        while fall_end + 1 < n and z[fall_end + 1] < -half:
            fall_end += 1
        rise_end, fall_start = first, last
        while rise_end + 1 < last and z[rise_end + 1] > half:
            rise_end += 1
        while fall_start - 1 > first and z[fall_start - 1] < -half:
            fall_start -= 1
        if max_edge is not None and (rise_end - rise_start + 1 > max_edge or fall_end - fall_start + 1 > max_edge):
            continue
        points = np.arange(rise_start + 1, fall_end + 1)
        if max_width is not None and points.size > max_width:
            continue
        mask[points] = True
    return mask


ALGORITHMS: dict[str, Callable[..., npt.NDArray[np.bool_]]] = {
    "whitaker-hayes": whitaker_hayes,
}


def find(values: npt.ArrayLike, algorithm: str = "whitaker-hayes", **parameters) -> npt.NDArray[np.bool_]:
    """Spikes of a 1-D signal by a registered algorithm, non-finite points left out.

    Parameters
    ----------
    values : array_like
        1-D signal, sorted along its axis; NaN and inf points are skipped and
        never flagged.
    algorithm : str, optional
        Key of :data:`ALGORITHMS` (default is ``"whitaker-hayes"``).
    **parameters
        Keyword arguments of the algorithm.

    Returns
    -------
    numpy.ndarray of bool
        Same length as ``values``, ``True`` at spike points.

    Raises
    ------
    ValueError
        For an unknown algorithm.
    TypeError
        For a parameter the algorithm does not take.
    """
    if algorithm not in ALGORITHMS:
        raise ValueError(f"unknown spike algorithm {algorithm!r}; known: {', '.join(ALGORITHMS)}")
    values = np.asarray(values, dtype=float)
    finite = np.isfinite(values)
    mask = np.zeros(values.size, dtype=bool)
    if finite.sum() >= 3:
        try:
            mask[finite] = ALGORITHMS[algorithm](values[finite], **parameters)
        except TypeError as error:
            raise TypeError(f"spike algorithm {algorithm!r}: {error}") from None
    return mask


def interpolate_spikes(values: npt.ArrayLike, mask: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """Replace the masked points by linear interpolation between their unmasked neighbours.

    Parameters
    ----------
    values : array_like
        1-D signal, sorted along its axis.
    mask : array_like of bool
        Points to replace, same length as ``values``.

    Returns
    -------
    numpy.ndarray of float
        A copy with the masked points replaced; at the ends of the range the
        nearest unmasked value is held. Unchanged if nothing is masked or
        everything is.
    """
    cleaned = np.asarray(values, dtype=float).copy()
    mask = np.asarray(mask, dtype=bool) & np.isfinite(cleaned)
    keep = ~mask & np.isfinite(cleaned)
    if mask.any() and keep.any():
        index = np.arange(cleaned.size)
        cleaned[mask] = np.interp(index[mask], index[keep], cleaned[keep])
    return cleaned
