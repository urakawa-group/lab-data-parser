"""Peak integration on the chromatograms of a :class:`GCData`.

Three layers:

- :func:`integrate_peak`: the arithmetic of one peak above a straight baseline.
- :func:`reintegrate_peaks`: a stored (vendor) peak table integrated again from
  the raw trace, with its own limits and baseline; checks the vendor's arithmetic.
- :func:`find_peaks` and :func:`integrate`: own detection, limits and baseline,
  so a vendor integration can be compared against an independent one
  (:func:`compare_peaks`).

Own integration, step by step: Savitzky-Golay smoothing; a baseline estimated by
iterative clipping (points further than ``baseline_clip_sigma`` from the current
baseline are masked, with a margin, and the baseline is refitted through the
rest), which treats positive and negative peaks alike; peaks of either polarity
found on the signal minus that baseline (:func:`scipy.signal.find_peaks`, height
and prominence in units of the noise, FWHM within bounds); each peak's limits
where its signal stays within ``level_sigma`` of the baseline for a fraction
of its FWHM, or at the lowest point towards a neighbour of the same polarity
(a valley); neighbours touching at a valley share one straight baseline (drop
line), any other peak gets a straight baseline between its limits.
"""

from __future__ import annotations

import tomllib
from pathlib import Path
from typing import Any, Literal, Mapping, Optional, Union

import numpy as np
import numpy.typing as npt
import pandas as pd
from pydantic import BaseModel, ConfigDict, Field, model_validator
import tomli_w
from scipy import ndimage, signal

from lab_data_parser.chromatography.core import GCData

Rule = Literal["trapezoid", "rectangle"]


class PeakIntegral(BaseModel):
    """Area, height and apex of one peak above its baseline."""

    model_config = ConfigDict(frozen=True)

    area: float  # magnitude, detector unit s
    height: float  # magnitude, detector unit
    retention_time: float  # apex, s
    polarity: int  # +1 for a peak above the baseline, -1 below (e.g. H2 on a TCD with He carrier)


def integrate_peak(time: npt.ArrayLike, values: npt.ArrayLike, start_time: float, end_time: float,
                   baseline_start: tuple[float, float], baseline_end: tuple[float, float],
                   rule: Rule = "trapezoid") -> PeakIntegral:
    """Integrate one peak above a straight baseline.

    Parameters
    ----------
    time : array-like
        Retention times in s, ascending.
    values : array-like
        Signal in detector units, same length.
    start_time, end_time : float
        Peak limits in s; samples within them (inclusive) are integrated.
    baseline_start, baseline_end : tuple of float
        ``(time, value)`` of the two baseline points; for a fused peak they
        may lie outside the peak limits.
    rule : {"trapezoid", "rectangle"}, optional
        Trapezoid rule (default, reproduces OpenLab EZChrom best) or the sum
        of the samples times the sampling interval.

    Returns
    -------
    PeakIntegral
        All NaN if a baseline value is NaN or no sample lies within the limits.
    """
    time = np.asarray(time, dtype=float)
    values = np.asarray(values, dtype=float)
    inside = (time >= start_time - 1e-9) & (time <= end_time + 1e-9) & np.isfinite(values)
    if not inside.any() or not np.all(np.isfinite([*baseline_start, *baseline_end])):
        return PeakIntegral(area=np.nan, height=np.nan, retention_time=np.nan, polarity=0)
    peak_time = time[inside]
    above = values[inside] - np.interp(peak_time, [baseline_start[0], baseline_end[0]],
                                       [baseline_start[1], baseline_end[1]])
    if rule == "trapezoid":
        signed = float(np.trapezoid(above, peak_time))
    else:
        signed = float(above.sum() * np.median(np.diff(time)))
    polarity = -1 if signed < 0 else 1
    apex = int(np.argmax(polarity * above))
    return PeakIntegral(area=abs(signed), height=float(polarity * above[apex]),
                        retention_time=float(peak_time[apex]), polarity=polarity)


def reintegrate_peaks(data: GCData, rule: Rule = "trapezoid") -> pd.DataFrame:
    """Re-integrate every stored peak from the raw trace, with the stored limits and baseline.

    Parameters
    ----------
    data : GCData
        With a peak table (the vendor's integration).
    rule : {"trapezoid", "rectangle"}, optional
        See :func:`integrate_peak`.

    Returns
    -------
    pandas.DataFrame
        The peak table of :meth:`GCData.get_peaks` plus ``area_reintegrated``,
        ``height_reintegrated``, ``retention_time_reintegrated``, ``polarity``
        and ``area_deviation`` (reintegrated / stored - 1).

    Raises
    ------
    ValueError
        If no peak table is stored.
    """
    peaks = data.get_peaks()
    if peaks.empty:
        raise ValueError("No peak table stored.")
    position = {int(injection): index for index, injection in enumerate(data.injection.tolist())}
    results = []
    for peak in peaks.itertuples(index=False):
        detector = str(peak.detector)
        result = integrate_peak(
            data.get_retention_time(detector), data.ds[detector].values[position[int(peak.injection)]],
            peak.start_time, peak.end_time, (peak.baseline_start_time, peak.baseline_start_value),
            (peak.baseline_end_time, peak.baseline_end_value), rule=rule,
        )
        results.append(dict(area_reintegrated=result.area, height_reintegrated=result.height,
                            retention_time_reintegrated=result.retention_time, polarity=result.polarity))
    table = pd.concat([peaks.reset_index(drop=True), pd.DataFrame(results)], axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        table["area_deviation"] = table["area_reintegrated"] / table["area"] - 1.0
    return table


# ----------------------------------------------------------------
# Own integration: settings, events, method
# ----------------------------------------------------------------

class IntegrationSettings(BaseModel):
    """Parameters of the own integration, all times in s, heights and areas in detector units.

    A ``settings`` event replaces any of them inside a time window; a peak takes
    the settings in force at its apex.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    smoothing_s: float = 2.0  # Savitzky-Golay window (order 2), global per detector
    height_sigma: float = 10.0  # minimum height and prominence above the baseline, in noise units
    min_fwhm_s: float = 4.0  # narrower peaks are spikes (valve switching)
    max_fwhm_s: float = 60.0  # broader ones are baseline wander
    min_height: float = 0.0
    max_height: float = float("inf")
    min_area: float = 0.0
    max_area: float = float("inf")
    level_sigma: float = 1.0  # a limit is where the signal is back within this many noise units
    hold_fraction: float = 0.25  # ... for this fraction of the peak's FWHM
    max_extent_fwhm: Optional[float] = None  # a limit at most this many FWHM from the apex (cuts a slow tail)
    polarity: Literal["both", "positive", "negative"] = "both"
    time_range: Optional[tuple[float, float]] = None  # apexes outside are ignored
    baseline_smoothing_s: float = 30.0
    baseline_clip_sigma: float = 4.0
    baseline_margin_s: float = 5.0
    baseline_iterations: int = 20


EventKind = Literal[
    "settings",                      # [start, end]: replace settings (threshold, widths, areas, heights, polarity, ...)
    "integration_off",               # [start, end]: no peak there, and no limit runs into it
    "horizontal_baseline",           # [start, end]: baseline of the peaks there horizontal, from their start level
    "backward_horizontal_baseline",  # [start, end]: ... from their end level
    "lowest_point_baseline",         # [start, end]: ... at the lowest signal in the window
    "valley_to_valley",              # [start, end]: fused peaks there get their own baseline, valley to valley
    "tangent_skim",                  # [start, end]: smaller peaks riding on a larger one get a baseline valley to end
    "manual_baseline",               # [start, end]: baseline of the peaks there from the signal at start to that at end
    "manual_peak",                   # [start, end]: a peak with exactly these limits, replacing what overlaps
    "disable_end_of_peak",           # [start, end]: the peaks there become one peak
    "split_peak",                    # start: a drop line at that time
    "force_peak_start",              # start: the peak running at that time (before its apex) starts there
    "force_peak_end",                # start: the peak running at that time (after its apex) ends there
    "reset_baseline",                # start: a fused cluster breaks there, each part with its own baseline
]

_POINT_EVENTS = {"split_peak", "force_peak_start", "force_peak_end", "reset_baseline"}


class IntegrationEvent(BaseModel):
    """One timed integration event, after the events of OpenLab EZChrom (reference guide, ch. 3)."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    kind: EventKind
    start: float  # s
    end: Optional[float] = None  # s; required for window events
    settings: dict[str, Any] = Field(default_factory=dict)  # for kind "settings"
    notes: str = ""

    @model_validator(mode="after")
    def _check(self) -> "IntegrationEvent":
        if self.kind not in _POINT_EVENTS and (self.end is None or self.end < self.start):
            raise ValueError(f"Event '{self.kind}' needs an end at or after its start")
        if self.kind == "settings":
            unknown = set(self.settings) - set(IntegrationSettings.model_fields)
            if unknown:
                raise ValueError(f"Unknown settings in event: {sorted(unknown)}")
        elif self.settings:
            raise ValueError(f"Event '{self.kind}' takes no settings")
        return self

    def covers(self, time: float) -> bool:
        """Whether a time lies in the event's window."""
        return self.start <= time <= (self.end if self.end is not None else self.start)


class IntegrationMethod(BaseModel):
    """Default settings plus timed events, for one detector."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    settings: IntegrationSettings = Field(default_factory=IntegrationSettings)
    events: list[IntegrationEvent] = Field(default_factory=list)

    def settings_at(self, time: float) -> IntegrationSettings:
        """Return the settings in force at a time (later ``settings`` events win)."""
        update: dict[str, Any] = {}
        for event in self.events:
            if event.kind == "settings" and event.covers(time):
                update.update(event.settings)
        return self.settings.model_copy(update=update) if update else self.settings

    def windows(self, kind: str) -> list[IntegrationEvent]:
        """Return the events of one kind."""
        return [event for event in self.events if event.kind == kind]

    def is_off(self, time: float) -> bool:
        """Whether integration is off at a time."""
        return any(event.covers(time) for event in self.windows("integration_off"))

    @classmethod
    def from_ezchrom_events(cls, events: list[Mapping[str, Any]], area_scale: float,
                            settings: Optional[IntegrationSettings] = None) -> tuple["IntegrationMethod", list[dict[str, Any]]]:
        """Translate the integration events of an OpenLab EZChrom method, as far as they translate.

        Integration Off, Horizontal Baseline, Valley To Valley, Tangent Skim,
        Manual Baseline, Manual Peak, Split Peak, Force Peak Start/End, Reset
        Baseline and Disable End Of Peak Detection map one to one; Negative
        Peak opens negative peaks in its window (OpenLab reports positive
        peaks only by default, so the method's polarity becomes positive);
        Minimum / Maximum Area and Height become settings in their window,
        areas multiplied by ``area_scale``. Threshold, Width and Shoulder
        Sensitivity are in OpenLab's own derivative and bunching units and
        are returned as not translated.

        Parameters
        ----------
        events : list of mapping
            One signal's events from
            :func:`lab_data_parser.chromatography.agilent.ezchrom.read_integration_events`.
        area_scale : float
            Detector units per raw count of the signal (``scale_factor``).
        settings : IntegrationSettings, optional
            Defaults to start from (default settings).

        Returns
        -------
        method : IntegrationMethod
            The translated method.
        not_translated : list of dict
            The events left out, with the reason.
        """
        one_to_one = {
            "Integration Off": "integration_off", "Horizontal Baseline": "horizontal_baseline",
            "Backward Horizontal Baseline": "backward_horizontal_baseline", "Lowest Point Horizontal Baseline": "lowest_point_baseline",
            "Valley To Valley": "valley_to_valley", "Tangent Skim": "tangent_skim", "Manual Baseline": "manual_baseline",
            "Manual Peak": "manual_peak", "Disable End Of Peak Detection": "disable_end_of_peak", "Split Peak": "split_peak",
            "Force Peak Start": "force_peak_start", "Force Peak End": "force_peak_end", "Reset Baseline": "reset_baseline",
        }
        limits = {"Minimum Area": ("min_area", area_scale), "Maximum Area": ("max_area", area_scale),
                  "Minimum Height": ("min_height", area_scale), "Maximum Height": ("max_height", area_scale)}
        base = (settings or IntegrationSettings()).model_copy(update={"polarity": "positive"})
        translated, skipped = [], []
        for event in events:
            name = event["event"]
            start, stop = event["start_min"] * 60.0, event["stop_min"] * 60.0
            key = name.title()
            if not event.get("enabled", True):
                skipped.append(dict(event, reason="disabled"))
            elif key in one_to_one:
                kind = one_to_one[key]
                translated.append(IntegrationEvent(kind=kind, start=start, end=None if kind in _POINT_EVENTS else stop,
                                                   notes=f"OpenLab: {name}"))
            elif key == "Negative Peak":
                translated.append(IntegrationEvent(kind="settings", start=start, end=stop, settings={"polarity": "both"},
                                                   notes=f"OpenLab: {name}"))
            elif key in limits:
                field, scale = limits[key]
                translated.append(IntegrationEvent(kind="settings", start=start, end=stop,
                                                   settings={field: event["value"] * scale}, notes=f"OpenLab: {name} {event['value']:g}"))
            else:
                skipped.append(dict(event, reason="OpenLab units, no equivalent"))
        return cls(settings=base, events=translated), skipped


MethodLike = Union[None, IntegrationSettings, IntegrationMethod, Mapping[str, Union[IntegrationSettings, IntegrationMethod]]]


def _as_method(method: Union[None, IntegrationSettings, IntegrationMethod]) -> IntegrationMethod:
    if method is None:
        return IntegrationMethod()
    if isinstance(method, IntegrationSettings):
        return IntegrationMethod(settings=method)
    return method


def _method_for(method: MethodLike, detector: str) -> IntegrationMethod:
    if method is None or isinstance(method, (IntegrationSettings, IntegrationMethod)):
        return _as_method(method)
    return _as_method(method.get(detector))


def estimate_noise(values: npt.ArrayLike) -> float:
    """Return the noise of a trace: robust standard deviation of its sample-to-sample differences over sqrt(2)."""
    values = np.asarray(values, dtype=float)
    differences = np.diff(values[np.isfinite(values)])
    return float(1.4826 * np.median(np.abs(differences - np.median(differences))) / np.sqrt(2.0))


def estimate_baseline(time: npt.ArrayLike, values: npt.ArrayLike, noise: float,
                      settings: IntegrationSettings = IntegrationSettings()) -> npt.NDArray:
    """Return a baseline by iterative clipping of points away from it, peaks of both polarities alike.

    Parameters
    ----------
    time, values : array-like
        The (smoothed) trace, finite values only.
    noise : float
        Noise of the trace, :func:`estimate_noise`.
    settings : IntegrationSettings, optional
        ``baseline_*`` parameters.

    Returns
    -------
    numpy.ndarray
        Baseline at every sample.
    """
    time = np.asarray(time, dtype=float)
    values = np.asarray(values, dtype=float)
    step = float(np.median(np.diff(time)))
    baseline = ndimage.median_filter(values, size=int(120.0 / step) | 1, mode="nearest")
    mask = np.zeros(len(values), dtype=bool)
    for _ in range(settings.baseline_iterations):
        masked = ndimage.binary_dilation(np.abs(values - baseline) > settings.baseline_clip_sigma * noise,
                                         iterations=max(1, int(settings.baseline_margin_s / step)))
        if masked.mean() > 0.9:
            break
        refitted = np.interp(time, time[~masked], values[~masked])
        refitted = ndimage.uniform_filter1d(refitted, max(1, int(settings.baseline_smoothing_s / step)), mode="nearest")
        converged = np.array_equal(masked, mask)
        mask, baseline = masked, refitted
        if converged:
            break
    return baseline


def _odd(samples: float) -> int:
    return max(5, int(round(samples)) | 1)


PEAK_TABLE_COLUMNS: tuple[str, ...] = (
    "retention_time", "start_time", "end_time", "baseline_start_time", "baseline_end_time",
    "baseline_start_value", "baseline_end_value", "height", "area", "polarity", "fwhm",
    "start_kind", "end_kind", "baseline_kind", "events",
)


class _Trace:
    """A trace prepared once for detection: smoothed, noise, baseline, residual."""

    def __init__(self, time: npt.NDArray, values: npt.NDArray, method: IntegrationMethod):
        finite = np.isfinite(values)
        self.time, self.values = time[finite], values[finite]
        self.step = float(np.median(np.diff(self.time)))
        self.smooth = signal.savgol_filter(self.values, _odd(method.settings.smoothing_s / self.step), 2)
        self.noise = estimate_noise(self.values)
        self.residual = self.smooth - estimate_baseline(self.time, self.smooth, self.noise, method.settings)
        self.off = np.array([method.is_off(time) for time in self.time]) if method.windows("integration_off") \
            else np.zeros(len(self.time), dtype=bool)

    def index(self, time: float) -> int:
        return int(np.clip(np.searchsorted(self.time, time), 0, len(self.time) - 1))


def _candidates(trace: _Trace, method: IntegrationMethod) -> list[dict[str, Any]]:
    """Apexes of both polarities that pass the settings in force at them."""
    thresholds = [method.settings.height_sigma] + [event.settings["height_sigma"] for event in method.windows("settings")
                                                   if "height_sigma" in event.settings]
    lowest = min(thresholds) * trace.noise
    found = []
    for polarity in (1, -1):
        oriented = np.clip(polarity * trace.residual, 0.0, None)  # peaks of the other polarity must not set the width
        apexes, properties = signal.find_peaks(oriented, height=lowest, prominence=lowest)
        if not len(apexes):
            continue
        widths = signal.peak_widths(oriented, apexes, rel_height=0.5)[0] * trace.step
        for apex, fwhm, prominence in zip(apexes, widths, properties["prominences"]):
            time = trace.time[apex]
            settings = method.settings_at(time)
            allowed = settings.polarity == "both" or (settings.polarity == "positive") == (polarity > 0)
            in_range = settings.time_range is None or settings.time_range[0] <= time <= settings.time_range[1]
            strong = oriented[apex] >= settings.height_sigma * trace.noise and prominence >= settings.height_sigma * trace.noise
            if allowed and in_range and strong and not trace.off[apex] and settings.min_fwhm_s <= fwhm <= settings.max_fwhm_s:
                found.append(dict(apex=int(apex), polarity=polarity, fwhm=float(fwhm), settings=settings, events=[]))
    return sorted(found, key=lambda peak: peak["apex"])


def _limits(trace: _Trace, peaks: list[dict[str, Any]]) -> None:
    """Walk out from every apex to its limits (level, valley, edge, or the border of an integration-off window)."""
    for index, peak in enumerate(peaks):
        settings, polarity = peak["settings"], peak["polarity"]
        threshold = settings.height_sigma * trace.noise
        level = settings.level_sigma * trace.noise
        hold = max(1, int(round(settings.hold_fraction * peak["fwhm"] / trace.step)))
        for direction, key in ((-1, "start"), (1, "end")):
            neighbour = index + direction
            has_neighbour = 0 <= neighbour < len(peaks)
            limit = peaks[neighbour]["apex"] if has_neighbour else (0 if direction < 0 else len(trace.time) - 1)
            same_polarity = has_neighbour and peaks[neighbour]["polarity"] == polarity
            position, lowest, quiet, kind = peak["apex"], peak["apex"], 0, None
            while position != limit:
                if trace.off[position + direction]:
                    kind = "edge"
                    break
                position += direction
                height = polarity * trace.residual[position]
                if height < polarity * trace.residual[lowest]:
                    lowest = position
                if same_polarity and height > polarity * trace.residual[lowest] + 0.5 * threshold:
                    position, kind = lowest, "valley"  # rising again towards the neighbour
                    break
                quiet = quiet + 1 if height < level else 0
                if quiet >= hold:
                    position, kind = position - direction * (hold - 1), "level"
                    break
            if kind is None:
                position, kind = (lowest, "valley") if same_polarity else (position, "edge")
            if settings.max_extent_fwhm is not None:
                reach = int(round(settings.max_extent_fwhm * peak["fwhm"] / trace.step))
                if abs(position - peak["apex"]) > reach:
                    position, kind = peak["apex"] + direction * reach, "extent"
            peak[key], peak[f"{key}_kind"] = position, kind


def _apply_peak_events(trace: _Trace, peaks: list[dict[str, Any]], method: IntegrationMethod) -> list[dict[str, Any]]:
    """Events that change which peaks exist and where they end."""
    for event in method.windows("disable_end_of_peak"):
        inside = [peak for peak in peaks if event.covers(trace.time[peak["apex"]])]
        if len(inside) > 1:
            merged = dict(inside[0], start=min(peak["start"] for peak in inside), end=max(peak["end"] for peak in inside),
                          start_kind=inside[0]["start_kind"], end_kind=inside[-1]["end_kind"],
                          events=inside[0]["events"] + ["disable_end_of_peak"])
            peaks = [peak for peak in peaks if peak not in inside] + [merged]
    for event in method.windows("split_peak"):
        at = trace.index(event.start)
        for peak in list(peaks):
            if peak["start"] < at < peak["end"]:
                left, right = dict(peak), dict(peak)
                left.update(end=at, end_kind="valley", events=peak["events"] + ["split_peak"])
                right_part = slice(at, peak["end"] + 1)
                right_apex = at + int(np.argmax(peak["polarity"] * trace.residual[right_part]))
                right.update(apex=right_apex, start=at, start_kind="valley", events=peak["events"] + ["split_peak"])
                if not (left["start"] <= left["apex"] <= at):
                    left["apex"] = peak["start"] + int(np.argmax(peak["polarity"] * trace.residual[peak["start"]:at + 1]))
                peaks = [p for p in peaks if p is not peak] + [left, right]
    for kind, key in (("force_peak_start", "start"), ("force_peak_end", "end")):
        for event in method.windows(kind):
            at = trace.index(event.start)
            for peak in peaks:  # only the peak running at that time, on the right side of its apex
                inside = peak["start"] <= at <= peak["end"]
                side = at < peak["apex"] if key == "start" else at > peak["apex"]
                if inside and side:
                    peak[key], peak[f"{key}_kind"] = at, "forced"
                    peak["events"] = peak["events"] + [kind]
    for event in method.windows("manual_peak"):
        start, end = trace.index(event.start), trace.index(event.end)
        peaks = [peak for peak in peaks if peak["end"] < start or peak["start"] > end]
        segment = trace.residual[start:end + 1]
        polarity = 1 if segment.max() >= -segment.min() else -1
        peaks.append(dict(apex=start + int(np.argmax(polarity * segment)), polarity=polarity, fwhm=float("nan"),
                          settings=method.settings_at(event.start), start=start, end=end, start_kind="forced",
                          end_kind="forced", events=["manual_peak"]))
    return sorted(peaks, key=lambda peak: peak["apex"])


def _baselines(trace: _Trace, peaks: list[dict[str, Any]], method: IntegrationMethod) -> None:
    """Baseline points of every peak: drop lines in fused clusters unless an event says otherwise."""
    resets = [trace.index(event.start) for event in method.windows("reset_baseline")]
    first = 0
    while first < len(peaks):
        last = first
        while (last + 1 < len(peaks) and peaks[last]["end_kind"] == "valley" and peaks[last + 1]["start_kind"] == "valley"
               and peaks[last]["end"] >= peaks[last + 1]["start"] - 1
               and not any(peaks[last]["apex"] < reset <= peaks[last + 1]["apex"] for reset in resets)):
            last += 1
        cluster = peaks[first:last + 1]
        for peak in cluster:
            peak["baseline_start"], peak["baseline_end"] = cluster[0]["start"], cluster[-1]["end"]
            peak["baseline_kind"] = "drop line" if len(cluster) > 1 else "straight"
            peak["baseline_values"] = None
            peak["cluster"] = (first, last)
        first = last + 1
    for peak in peaks:
        apex_time = trace.time[peak["apex"]]
        if any(event.covers(apex_time) for event in method.windows("valley_to_valley")) and peak["baseline_kind"] == "drop line":
            peak["baseline_start"], peak["baseline_end"], peak["baseline_kind"] = peak["start"], peak["end"], "valley to valley"
            peak["events"] = peak["events"] + ["valley_to_valley"]
        for event in method.windows("manual_baseline"):
            if event.covers(apex_time):
                peak["baseline_start"], peak["baseline_end"] = trace.index(event.start), trace.index(event.end)
                peak["baseline_kind"], peak["events"] = "manual", peak["events"] + ["manual_baseline"]
        for kind in ("horizontal_baseline", "backward_horizontal_baseline", "lowest_point_baseline"):
            for event in method.windows(kind):
                if event.covers(apex_time):
                    if kind == "horizontal_baseline":
                        level = trace.smooth[peak["baseline_start"]]
                    elif kind == "backward_horizontal_baseline":
                        level = trace.smooth[peak["baseline_end"]]
                    else:
                        window = slice(trace.index(event.start), trace.index(event.end) + 1)
                        level = float(np.min(trace.smooth[window]) if peak["polarity"] > 0 else np.max(trace.smooth[window]))
                    peak["baseline_values"] = (level, level)
                    peak["baseline_kind"], peak["events"] = kind.replace("_", " "), peak["events"] + [kind]
    for event in method.windows("tangent_skim"):
        for peak in peaks:
            first, last = peak.get("cluster", (0, 0))
            if first == last or not event.covers(trace.time[peak["apex"]]):
                continue
            mother = max(peaks[first:last + 1], key=lambda other: abs(trace.residual[other["apex"]]))
            if peak is not mother and peak["apex"] > mother["apex"]:
                peak["baseline_start"], peak["baseline_end"] = peak["start"], peak["end"]
                peak["baseline_kind"], peak["events"] = "tangent skim", peak["events"] + ["tangent_skim"]
                peak["mother"] = mother


def find_peaks(time: npt.ArrayLike, values: npt.ArrayLike,
               method: Union[None, IntegrationSettings, IntegrationMethod] = None) -> pd.DataFrame:
    """Detect, delimit and integrate the peaks of one chromatogram.

    Parameters
    ----------
    time : array-like
        Retention times in s, ascending, evenly sampled.
    values : array-like
        Signal in detector units; NaN samples (padding) are dropped.
    method : IntegrationSettings or IntegrationMethod, optional
        Settings, or settings plus timed events (default settings).

    Returns
    -------
    pandas.DataFrame
        One row per peak in time order, columns :data:`PEAK_TABLE_COLUMNS`
        (times in s): the peak table plus ``polarity``, ``fwhm``,
        ``start_kind`` / ``end_kind`` (``level``, ``valley``, ``edge``,
        ``extent``, ``forced``), ``baseline_kind`` and the ``events`` that acted on it.
    """
    method = _as_method(method)
    trace = _Trace(np.asarray(time, dtype=float), np.asarray(values, dtype=float), method)
    peaks = _candidates(trace, method)
    _limits(trace, peaks)
    peaks = _apply_peak_events(trace, peaks, method)
    _baselines(trace, peaks, method)
    rows, results = [], {}
    for number, peak in enumerate(peaks):
        start_point, end_point = peak["baseline_start"], peak["baseline_end"]
        values_at = peak["baseline_values"] or (trace.smooth[start_point], trace.smooth[end_point])
        baseline_start = (float(trace.time[start_point]), float(values_at[0]))
        baseline_end = (float(trace.time[end_point]), float(values_at[1]))
        result = integrate_peak(trace.time, trace.values, trace.time[peak["start"]], trace.time[peak["end"]],
                                baseline_start, baseline_end)
        results[id(peak)] = result
        rows.append(dict(
            retention_time=result.retention_time, start_time=float(trace.time[peak["start"]]),
            end_time=float(trace.time[peak["end"]]), baseline_start_time=baseline_start[0],
            baseline_end_time=baseline_end[0], baseline_start_value=baseline_start[1],
            baseline_end_value=baseline_end[1], height=result.height, area=result.area, polarity=peak["polarity"],
            fwhm=peak["fwhm"], start_kind=peak["start_kind"], end_kind=peak["end_kind"],
            baseline_kind=peak["baseline_kind"], events=",".join(peak["events"]),
        ))
    for number, peak in enumerate(peaks):  # a skimmed rider's area comes off its mother
        mother = peak.get("mother")
        if mother is not None:
            mother_row = rows[peaks.index(mother)]
            extended = integrate_peak(trace.time, trace.values, trace.time[mother["start"]], trace.time[peak["end"]],
                                      (mother_row["baseline_start_time"], mother_row["baseline_start_value"]),
                                      (mother_row["baseline_end_time"], mother_row["baseline_end_value"]))
            mother_row["area"] = extended.area - rows[number]["area"] - sum(
                rows[peaks.index(other)]["area"] for other in peaks
                if other is not peak and other is not mother and other.get("mother") is None
                and other.get("cluster") == mother.get("cluster") and mother["start"] <= other["apex"] <= peak["end"])
            mother_row["end_time"] = rows[number]["end_time"]
    table = pd.DataFrame(rows, columns=list(PEAK_TABLE_COLUMNS))
    if table.empty:
        return table
    keep = []
    for row, peak in zip(table.itertuples(index=False), peaks):
        settings = peak["settings"]
        keep.append("manual_peak" in peak["events"] or (
            settings.min_area <= row.area <= settings.max_area and settings.min_height <= row.height <= settings.max_height))
    return table[keep].reset_index(drop=True)


def find_all_peaks(data: GCData, method: MethodLike = None, detectors: Optional[list[str]] = None) -> pd.DataFrame:
    """Run :func:`find_peaks` on every injection and detector.

    Parameters
    ----------
    data : GCData
        The chromatograms.
    method : IntegrationSettings, IntegrationMethod or mapping of detector to either, optional
        Default settings for a detector without an entry.
    detectors : list of str, optional
        Only these (default all).

    Returns
    -------
    pandas.DataFrame
        The columns of :func:`find_peaks` plus ``injection`` and ``detector``,
        ``species`` empty (see :func:`identify_peaks`).
    """
    tables = []
    for detector in detectors or data.detectors:
        time = data.get_retention_time(detector)
        detector_method = _method_for(method, detector)
        for position, injection in enumerate(data.injection.tolist()):
            table = find_peaks(time, data.ds[detector].values[position], detector_method)
            tables.append(table.assign(injection=int(injection), detector=detector, species=""))
    return pd.concat(tables, ignore_index=True) if tables else pd.DataFrame()


def identify_peaks(peaks: pd.DataFrame, windows: Mapping[str, Mapping[str, tuple[float, float]]],
                   centres: Optional[Mapping[str, Mapping[str, float]]] = None) -> pd.DataFrame:
    """Name peaks by retention window.

    Without ``centres`` every window takes its largest peak, and windows on one
    detector must not overlap. With ``centres`` (expected retention times)
    windows may overlap, as in OpenLab: all pairs of species and peak inside
    the species' window are taken in order of distance to the expected time,
    each species and each peak at most once (the closest pair wins).

    Parameters
    ----------
    peaks : pandas.DataFrame
        A peak table with ``injection``, ``detector``, ``retention_time`` (s), ``area``.
    windows : mapping
        ``{detector: {species: (start_s, end_s)}}``.
    centres : mapping, optional
        ``{detector: {species: s}}``, the expected retention times.

    Returns
    -------
    pandas.DataFrame
        Copy with ``species`` filled; peaks not chosen keep "".

    Raises
    ------
    ValueError
        If windows overlap on a detector without centres.
    """
    for detector, table in windows.items():
        if centres and detector in centres:
            continue
        spans = sorted(table.values())
        for (start, end), (next_start, _) in zip(spans, spans[1:]):
            if next_start < end:
                raise ValueError(f"Retention windows overlap on {detector} (give centres to resolve): {spans}")
    result = peaks.copy()
    result["species"] = ""
    for (injection, detector), group in result.groupby(["injection", "detector"]):
        table = windows.get(detector, {})
        expected = (centres or {}).get(detector)
        pairs = []
        for species, (start, end) in table.items():
            inside = group[(group["retention_time"] >= start) & (group["retention_time"] <= end)]
            for index, peak in inside.iterrows():
                rank = abs(peak["retention_time"] - expected[species]) if expected else -peak["area"]
                pairs.append((rank, species, index))
        taken_species, taken_peaks = set(), set()
        for _, species, index in sorted(pairs):
            if species in taken_species or index in taken_peaks:
                continue
            result.loc[index, "species"] = species
            taken_species.add(species)
            taken_peaks.add(index)
    return result


def integrate(data: GCData, method: MethodLike = None,
              windows: Optional[Mapping[str, Mapping[str, tuple[float, float]]]] = None,
              centres: Optional[Mapping[str, Mapping[str, float]]] = None) -> GCData:
    """Return a new ``GCData`` with an own integration instead of the stored analysis.

    The chromatograms stay; the vendor's peak table and species results are
    dropped (they remain on ``data``). With ``windows`` the peaks are
    identified (:func:`identify_peaks`) and the species areas and heights are
    filled, amounts stay NaN until a calibration is applied.

    Parameters
    ----------
    data : GCData
        The chromatograms (any analysis is ignored).
    method : IntegrationSettings, IntegrationMethod or mapping of detector to either, optional
        How to integrate (default settings).
    windows : mapping, optional
        ``{detector: {species: (start_s, end_s)}}`` for identification.
    centres : mapping, optional
        ``{detector: {species: s}}``, expected retention times; windows may
        then overlap (see :func:`identify_peaks`).

    Returns
    -------
    GCData
        ``attrs["analysis_source"]`` is ``"lab_data_parser integration"``,
        ``attrs["integration_method"]`` the methods used, per detector.
    """
    peaks = find_all_peaks(data, method)
    if windows:
        peaks = identify_peaks(peaks, windows, centres)
    records = data.to_injections()
    extra = ["polarity", "fwhm", "start_kind", "end_kind", "baseline_kind", "events"]
    for position, record in enumerate(records):
        injection = int(data.injection[position])
        rows = peaks[peaks["injection"] == injection] if not peaks.empty else peaks
        record["peaks"] = rows.drop(columns=["injection"] + extra, errors="ignore").to_dict("records")
        record["species"] = [
            dict(detector=detector, species=species, amount=None, amount_unit="",
                 area=float(rows[(rows["detector"] == detector) & (rows["species"] == species)]["area"].sum())
                 if ((rows["detector"] == detector) & (rows["species"] == species)).any() else None,
                 height=float(rows[(rows["detector"] == detector) & (rows["species"] == species)]["height"].max())
                 if ((rows["detector"] == detector) & (rows["species"] == species)).any() else None)
            for detector, table in (windows or {}).items() for species in table
        ]
    used = {detector: _method_for(method, detector).model_dump(mode="json") for detector in data.detectors}
    attrs = {key: value for key, value in data.ds.attrs.items() if key not in ("history", "tos_start")}
    attrs.update(analysis_source="lab_data_parser integration", integration_method=used)
    attrs.pop("integration_settings", None)
    result = GCData.from_injections(records, attrs=attrs, tos_start=data.tos_start)
    ds = result.ds.copy()
    ds.attrs["history"] = list(data.ds.attrs.get("history", []))
    return GCData(ds=ds)


def windows_from_ezchrom_peak_table(table: Mapping[str, list[Mapping[str, Any]]], signals: Mapping[str, str],
                                    convention: Any = None) -> tuple[dict[str, dict[str, tuple[float, float]]],
                                                                     dict[str, dict[str, float]]]:
    """Retention windows and expected times from an OpenLab peak table, species renamed to a convention.

    Parameters
    ----------
    table : mapping
        Output of :func:`lab_data_parser.chromatography.agilent.ezchrom.read_peak_table`.
    signals : mapping
        Detector -> OpenLab signal name, e.g. ``{"fid": "Front Signal"}``.
    convention : None, str, Path, dict or SpeciesConvention, optional
        Naming convention of the species (default the standard one).

    Returns
    -------
    windows, centres : dict
        ``{detector: {species: (start_s, end_s)}}`` and ``{detector: {species: s}}``,
        enabled compounds only.
    """
    from lab_data_parser.naming.species.convention import get_convention

    resolved = get_convention(convention)
    windows: dict[str, dict[str, tuple[float, float]]] = {}
    centres: dict[str, dict[str, float]] = {}
    for detector, signal_name in signals.items():
        for compound in table.get(signal_name, []):
            if not compound["enabled"]:
                continue
            species = resolved.get_canonical(compound["name"], "keep")
            expected = compound["expected_retention_time_min"] * 60.0
            half = compound["retention_window_min"] * 60.0
            windows.setdefault(detector, {})[species] = (expected - half, expected + half)
            centres.setdefault(detector, {})[species] = expected
    return windows, centres


Windows = Mapping[str, Mapping[str, tuple[float, float]]]


class IntegrationRecipe(BaseModel):
    """How a set of chromatograms is integrated and identified: a method per detector plus retention windows.

    Kept as ``integration_<id>.toml`` with the data. Times in the file are in
    minutes (``start_min``, ``end_min``, windows), settings in s and detector
    units; in the model everything is in s.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    id: str
    methods: dict[str, IntegrationMethod] = Field(default_factory=dict)
    windows: dict[str, dict[str, tuple[float, float]]] = Field(default_factory=dict)  # s
    centres: dict[str, dict[str, float]] = Field(default_factory=dict)  # s, expected retention times
    info: dict[str, Any] = Field(default_factory=dict)

    @classmethod
    def from_toml(cls, path: Union[str, Path]) -> "IntegrationRecipe":
        """Read an integration recipe.

        Layout::

            [integration]
            id = "..."
            ...                                   # anything else is kept in ``info``

            [detectors.<detector>.settings]       # IntegrationSettings, s and detector units
            height_sigma = 10.0

            [[detectors.<detector>.events]]       # IntegrationEvent, times in min
            kind = "integration_off"
            start_min = 0.0
            end_min = 3.5
            settings = { ... }                    # only for kind = "settings"

            [identification.<detector>]           # retention windows in min, either
            <species> = [<start>, <end>]          # a window (largest peak, no overlap), or
            <species> = { expected = <min>, window = <half width min> }   # OpenLab style, overlap allowed

        Parameters
        ----------
        path : str or Path
            The TOML file.

        Returns
        -------
        IntegrationRecipe
            Times converted to s.
        """
        path = Path(path)
        with path.open("rb") as handle:
            content = tomllib.load(handle)
        header = dict(content.get("integration", {}))
        methods = {}
        for detector, table in content.get("detectors", {}).items():
            events = []
            for event in table.get("events", []):
                event = dict(event)
                start = event.pop("start_min") * 60.0
                end = event.pop("end_min", None)
                events.append(IntegrationEvent(start=start, end=None if end is None else end * 60.0, **event))
            methods[detector] = IntegrationMethod(settings=IntegrationSettings(**table.get("settings", {})), events=events)
        windows: dict[str, dict[str, tuple[float, float]]] = {}
        centres: dict[str, dict[str, float]] = {}
        for detector, table in content.get("identification", {}).items():
            for species, span in table.items():
                if isinstance(span, dict):
                    expected, half = span["expected"] * 60.0, span["window"] * 60.0
                    windows.setdefault(detector, {})[species] = (expected - half, expected + half)
                    centres.setdefault(detector, {})[species] = expected
                else:
                    windows.setdefault(detector, {})[species] = (span[0] * 60.0, span[1] * 60.0)
        return cls(id=header.pop("id", path.stem), methods=methods, windows=windows, centres=centres, info=header)

    def to_toml(self, path: Union[str, Path]) -> None:
        """Write the recipe as TOML, the layout :meth:`from_toml` reads.

        Times are written in minutes rounded to 1e-4 min (6 ms).

        Parameters
        ----------
        path : str or Path
            Target file.
        """
        defaults = IntegrationSettings()
        detectors = {}
        for detector, method in self.methods.items():
            settings = {key: value for key, value in method.settings.model_dump().items()
                        if value != getattr(defaults, key) and value is not None}
            events = []
            for event in method.events:
                record: dict[str, Any] = {"kind": event.kind, "start_min": round(event.start / 60.0, 4)}
                if event.end is not None:
                    record["end_min"] = round(event.end / 60.0, 4)
                if event.settings:
                    record["settings"] = dict(event.settings)
                if event.notes:
                    record["notes"] = event.notes
                events.append(record)
            detectors[detector] = {"settings": settings, "events": events}
        content: dict[str, Any] = {"integration": {"id": self.id, **self.info}, "detectors": detectors}
        if self.windows:
            identification: dict[str, dict[str, Any]] = {}
            for detector, table in self.windows.items():
                for species, (start, end) in table.items():
                    expected = self.centres.get(detector, {}).get(species)
                    identification.setdefault(detector, {})[species] = (
                        {"expected": round(expected / 60.0, 4), "window": round((end - start) / 120.0, 4)}
                        if expected is not None else [round(start / 60.0, 4), round(end / 60.0, 4)])
            content["identification"] = identification
        with Path(path).open("wb") as handle:
            tomli_w.dump(content, handle)

    def apply(self, data: GCData) -> GCData:
        """Integrate and identify, :meth:`GCData.integrate` with this recipe."""
        result = data.integrate(self.methods, windows=self.windows or None, centres=self.centres or None)
        ds = result.ds.copy()
        ds.attrs["integration_recipe"] = self.id
        return GCData(ds=ds)


def compare_peaks(reference: GCData, other: Union[GCData, pd.DataFrame], tolerance_s: float = 10.0) -> pd.DataFrame:
    """Match the peaks of two integrations of the same chromatograms by apex.

    Parameters
    ----------
    reference : GCData
        Integration whose peak table is matched against (e.g. the vendor's,
        with species).
    other : GCData or pandas.DataFrame
        The other integration, a ``GCData`` or a table of :func:`find_all_peaks`.
    tolerance_s : float, optional
        Largest apex distance for a match (default 10 s).

    Returns
    -------
    pandas.DataFrame
        One row per reference peak: its ``injection``, ``detector``, ``species``,
        ``retention_time``, limits and ``area``; the matched peak's columns with
        suffix ``_other`` (NaN without a match); and ``area_deviation`` (other /
        reference - 1), ``start_shift`` and ``end_shift`` (s, other - reference).
    """
    left = reference.get_peaks()
    right = other.get_peaks() if isinstance(other, GCData) else other
    keep = ["retention_time", "start_time", "end_time", "area", "height"]
    rows = []
    for peak in left.itertuples(index=False):
        candidates = right[(right["injection"] == peak.injection) & (right["detector"] == peak.detector)]
        distance = (candidates["retention_time"] - peak.retention_time).abs()
        match = candidates.loc[distance.idxmin()] if len(candidates) and distance.min() <= tolerance_s else None
        row = {"injection": peak.injection, "detector": peak.detector, "species": peak.species,
               **{column: getattr(peak, column) for column in keep}}
        row.update({f"{column}_other": (match[column] if match is not None else np.nan) for column in keep})
        rows.append(row)
    table = pd.DataFrame(rows)
    with np.errstate(divide="ignore", invalid="ignore"):
        table["area_deviation"] = table["area_other"] / table["area"] - 1.0
    table["start_shift"] = table["start_time_other"] - table["start_time"]
    table["end_shift"] = table["end_time_other"] - table["end_time"]
    return table
