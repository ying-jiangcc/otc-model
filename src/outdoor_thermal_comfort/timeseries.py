"""Time-series model interface with configurable signal preprocessing."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from math import isfinite

import numpy as np
from scipy.signal import savgol_filter

from .dynamic import calculate_swi, classify_dynamic_mode, critical_rate_threshold, predict_dynamic_step
from .parameters import SEGMENTS
from .signals import weighted_mean_skin_temperature_series
from .steady_state import TSVPrediction, validate_temperatures


@dataclass(frozen=True)
class SignalProcessingConfig:
    """Provisional filter settings; all values are exposed for later revision."""

    savgol_window_points: int = 11
    savgol_polyorder: int = 2
    derivative_ewm_span: int = 10
    model_window_seconds: float = 30.0

    def __post_init__(self) -> None:
        if self.savgol_window_points < 3 or self.savgol_window_points % 2 != 1:
            raise ValueError("savgol_window_points must be an odd integer >= 3")
        if not 0 <= self.savgol_polyorder < self.savgol_window_points:
            raise ValueError("savgol_polyorder must be smaller than savgol_window_points")
        if self.derivative_ewm_span < 1:
            raise ValueError("derivative_ewm_span must be >= 1")
        if self.model_window_seconds <= 0:
            raise ValueError("model_window_seconds must be positive")


@dataclass(frozen=True)
class TimeSeriesPrediction:
    """Predictions at each sample; early rows are None until a full window exists."""

    time_seconds: tuple[float, ...]
    predictions: tuple[TSVPrediction | None, ...]


def _ewma(values: np.ndarray, span: int) -> np.ndarray:
    alpha = 2.0 / (span + 1.0)
    result = np.empty_like(values, dtype=float)
    result[0] = values[0]
    for index in range(1, len(values)):
        result[index] = alpha * values[index] + (1.0 - alpha) * result[index - 1]
    return result


def _temperature_rate(values: np.ndarray, interval: float, config: SignalProcessingConfig) -> np.ndarray:
    rates = np.empty_like(values, dtype=float)
    rates[1:] = np.diff(values) / interval
    rates[0] = rates[1]
    return _ewma(rates, config.derivative_ewm_span)


def predict_time_series(
    skin_temperatures: Mapping[str, Sequence[float]],
    *,
    sample_interval_seconds: float = 1.0,
    time_seconds: Sequence[float] | None = None,
    mean_radiant_temperature_c: Sequence[float] | None = None,
    wind_speed_m_s: Sequence[float] | None = None,
    config: SignalProcessingConfig = SignalProcessingConfig(),
    posture: str = "standing",
) -> TimeSeriesPrediction:
    """Predict local and overall TSV throughout a regular-sampled time series.

    Step-up vs. step-down is selected at each sample from the sign of the
    backward-window mean-skin-temperature rate. Positive selects step-up;
    zero or negative selects step-down. Each segment's dynamic mode is
    independently classified from its 30 s absolute-rate exceedance fraction.
    SWI is applied only to step-down points when both environment series are
    supplied. The Savitzky-Golay and EWMA defaults are provisional because the
    papers do not report their filter hyperparameters.
    """
    missing = set(SEGMENTS) - set(skin_temperatures)
    if missing:
        raise ValueError(f"Missing skin-temperature series for: {', '.join(sorted(missing))}")
    if not isfinite(sample_interval_seconds) or sample_interval_seconds <= 0:
        raise ValueError("sample_interval_seconds must be positive and finite")
    if (mean_radiant_temperature_c is None) != (wind_speed_m_s is None):
        raise ValueError("Provide both mean_radiant_temperature_c and wind_speed_m_s, or neither")

    arrays = {segment: np.asarray(skin_temperatures[segment], dtype=float) for segment in SEGMENTS}
    lengths = {len(values) for values in arrays.values()}
    if len(lengths) != 1:
        raise ValueError("All 11 skin-temperature series must have the same length")
    n_samples = lengths.pop()
    if n_samples < max(config.savgol_window_points, 2):
        raise ValueError("The time series is shorter than the configured filter requirement")
    if any(not np.isfinite(values).all() for values in arrays.values()):
        raise ValueError("Skin-temperature series must not contain missing or non-finite values")

    if time_seconds is None:
        times = np.arange(n_samples, dtype=float) * sample_interval_seconds
        interval = sample_interval_seconds
    else:
        times = np.asarray(time_seconds, dtype=float)
        if len(times) != n_samples or not np.isfinite(times).all():
            raise ValueError("time_seconds must be finite and match the skin-temperature series length")
        intervals = np.diff(times)
        if len(intervals) == 0 or not np.allclose(intervals, intervals[0], rtol=1e-3, atol=1e-6):
            raise ValueError("time_seconds must be regularly sampled; resample irregular data first")
        interval = float(intervals[0])
        if interval <= 0:
            raise ValueError("time_seconds must be strictly increasing")

    mean_radiant = wind_speed = None
    if mean_radiant_temperature_c is not None:
        mean_radiant = np.asarray(mean_radiant_temperature_c, dtype=float)
        wind_speed = np.asarray(wind_speed_m_s, dtype=float)
        if len(mean_radiant) != n_samples or len(wind_speed) != n_samples:
            raise ValueError("SWI input series must match the skin-temperature series length")
        if not np.isfinite(mean_radiant).all() or not np.isfinite(wind_speed).all():
            raise ValueError("SWI input series must not contain missing or non-finite values")

    smoothed = {
        segment: savgol_filter(
            values,
            window_length=config.savgol_window_points,
            polyorder=config.savgol_polyorder,
            mode="interp",
        )
        for segment, values in arrays.items()
    }
    mean_skin = weighted_mean_skin_temperature_series(smoothed)
    local_rates = {
        segment: _temperature_rate(values, interval, config)
        for segment, values in smoothed.items()
    }
    mean_rates = _temperature_rate(mean_skin, interval, config)
    window_samples = max(1, int(round(config.model_window_seconds / interval)))

    predictions: list[TSVPrediction | None] = [None] * n_samples
    for index in range(window_samples - 1, n_samples):
        start = index - window_samples + 1
        local_rates_30s = {
            segment: float(np.mean(rate[start : index + 1]))
            for segment, rate in local_rates.items()
        }
        mean_rate_30s = float(np.mean(mean_rates[start : index + 1]))
        phase = "step_up" if mean_rate_30s > 0 else "step_down"
        modes = {
            segment: classify_dynamic_mode(
                local_rates[segment][start : index + 1],
                critical_rate_threshold(segment, phase, posture=posture),
            )
            for segment in SEGMENTS
        }
        swi = None
        if phase == "step_down" and mean_radiant is not None and wind_speed is not None:
            swi = calculate_swi(float(mean_radiant[index]), float(wind_speed[index]))

        current_temperatures = {segment: float(smoothed[segment][index]) for segment in SEGMENTS}
        validate_temperatures(current_temperatures)
        predictions[index] = predict_dynamic_step(
            current_temperatures,
            local_rates_30s,
            mean_rate_30s,
            modes,
            phase=phase,
            swi=swi,
        )
    return TimeSeriesPrediction(tuple(float(value) for value in times), tuple(predictions))
