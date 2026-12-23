"""Dynamic TSV equations, mode classification, and combined predictions.

This numerical core expects already-smoothed rates of change. The papers do
not specify every smoothing hyperparameter, so raw-signal preprocessing is
deliberately not guessed here.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence

from .overall import weighted_overall_tsv
from .parameters import (
    SEGMENTS,
    STEP_DOWN_COEFFICIENTS,
    STEP_DOWN_THRESHOLDS,
    STEP_UP_COEFFICIENTS,
    STEP_UP_THRESHOLDS,
    SWI_CORRECTION,
    DynamicCoefficient,
)
from .steady_state import TSVPrediction, predict_steady_state, validate_temperatures


def classify_dynamic_mode(
    derivative_window: Sequence[float],
    threshold_c_per_s: float,
    *,
    exceedance_fraction: float = 0.5,
) -> str:
    """Classify a 30 s derivative window using the published exceedance rule.

    The source studies use a 30 s window; more or fewer samples can be passed
    for non-1 Hz data, but the caller should ensure that the window is 30 s.
    """
    if len(derivative_window) == 0:
        raise ValueError("derivative_window cannot be empty")
    fraction = sum(abs(float(rate)) > threshold_c_per_s for rate in derivative_window) / len(derivative_window)
    return "highly_dynamic" if fraction > exceedance_fraction else "weakly_dynamic"


def critical_rate_threshold(segment: str, phase: str, *, posture: str = "standing") -> float:
    """Return the published critical absolute skin-temperature rate (°C/s)."""
    if segment not in SEGMENTS:
        raise ValueError(f"Unknown segment: {segment}")
    if phase == "step_up":
        return STEP_UP_THRESHOLDS[segment]
    if phase == "step_down":
        if segment == "thigh":
            if posture not in {"sitting", "standing"}:
                raise ValueError("posture for step-down thigh must be 'sitting' or 'standing'")
            return STEP_DOWN_THRESHOLDS[f"thigh_{posture}"]
        return STEP_DOWN_THRESHOLDS[segment]
    raise ValueError("phase must be 'step_up' or 'step_down'")


def calculate_swi(mean_radiant_temperature_c: float, wind_speed_m_s: float) -> float:
    """Calculate the published normalized Combined Sun and Wind Index."""
    if not 12.0 <= mean_radiant_temperature_c <= 64.0:
        raise ValueError("SWI is calibrated for mean radiant temperature 12–64 °C")
    if not 0.0 <= wind_speed_m_s <= 4.0:
        raise ValueError("SWI is calibrated for wind speed 0–4 m/s")
    return (mean_radiant_temperature_c - 12.0) / 52.0 - wind_speed_m_s / 4.0


def dynamic_term(
    segment: str,
    phase: str,
    mode: str,
    local_rate_c_per_s: float,
    mean_rate_c_per_s: float,
) -> float:
    """Evaluate one segment's published step-up or step-down dynamic term."""
    if segment not in SEGMENTS:
        raise ValueError(f"Unknown segment: {segment}")
    if phase not in {"step_up", "step_down"}:
        raise ValueError("phase must be 'step_up' or 'step_down'")
    if mode not in {"highly_dynamic", "weakly_dynamic"}:
        raise ValueError("mode must be 'highly_dynamic' or 'weakly_dynamic'")

    mode_index = 0 if mode == "highly_dynamic" else 1
    if phase == "step_up":
        coefficient = STEP_UP_COEFFICIENTS[segment][mode_index]
        # In the step-up weakly-dynamic fits, K2 multiplies mean skin rate.
        # The highly-dynamic calf fit uses both local and mean rates.
        return _apply_coefficient(coefficient, local_rate_c_per_s, mean_rate_c_per_s)
    coefficient = STEP_DOWN_COEFFICIENTS[segment][mode_index]
    return _apply_coefficient(coefficient, local_rate_c_per_s, mean_rate_c_per_s)


def _apply_coefficient(
    coefficient: DynamicCoefficient,
    local_rate_c_per_s: float,
    mean_rate_c_per_s: float,
) -> float:
    value = coefficient.k3
    if coefficient.k1_local is not None:
        value += coefficient.k1_local * local_rate_c_per_s
    if coefficient.k2_mean is not None:
        value += coefficient.k2_mean * mean_rate_c_per_s
    return value


def predict_dynamic_step(
    temperatures: Mapping[str, float],
    local_rates_c_per_s: Mapping[str, float],
    mean_rate_c_per_s: float,
    modes: Mapping[str, str],
    *,
    phase: str,
    swi: float | None = None,
) -> TSVPrediction:
    """Combine steady-state and dynamic predictions for one time point.

    `local_rates_c_per_s` and `mean_rate_c_per_s` should be the published
    backward 30 s average of the smoothed derivatives. `modes` provides a
    separately classified mode for each segment. For step-down predictions,
    provide an SWI value to include the published solar/wind correction.
    Omitting SWI currently leaves that correction out.
    """
    validate_temperatures(temperatures)
    missing = set(SEGMENTS) - set(local_rates_c_per_s) | (set(SEGMENTS) - set(modes))
    if missing:
        raise ValueError(f"Missing dynamic inputs for: {', '.join(sorted(missing))}")

    parameter_set = "2025" if phase == "step_up" else "2026_updated"
    steady = predict_steady_state(temperatures, parameter_set=parameter_set)
    local: dict[str, dict[str, float]] = {}
    for segment in SEGMENTS:
        dynamic = dynamic_term(
            segment,
            phase,
            modes[segment],
            float(local_rates_c_per_s[segment]),
            float(mean_rate_c_per_s),
        )
        correction = 0.0
        if phase == "step_down" and swi is not None:
            k, b = SWI_CORRECTION[segment]
            correction = k * swi + b
        local[segment] = {
            key: steady.local[segment][key] + dynamic + correction
            for key in ("mean", "p10", "p90")
        }
    return TSVPrediction(local=local, overall=weighted_overall_tsv(local))
