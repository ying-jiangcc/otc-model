"""Steady-state local and whole-body TSV predictions."""

from __future__ import annotations

from dataclasses import dataclass
from math import exp
from collections.abc import Mapping

from .overall import weighted_overall_tsv
from .parameters import (
    NEUTRAL_SKIN_TEMPERATURE_C,
    SEGMENTS,
    STEADY_2025,
    STEADY_2026_UPDATED,
    SteadyQuantileCoefficient,
)


@dataclass(frozen=True)
class TSVPrediction:
    local: dict[str, dict[str, float]]
    overall: dict[str, float]


def validate_temperatures(temperatures: Mapping[str, float]) -> None:
    missing = set(SEGMENTS) - set(temperatures)
    if missing:
        raise ValueError(f"Missing skin temperatures for: {', '.join(sorted(missing))}")
    for segment in SEGMENTS:
        value = float(temperatures[segment])
        if not (-20.0 < value < 60.0):
            raise ValueError(f"Unreasonable skin temperature for {segment}: {value}")


def _evaluate(temperature: float, neutral: float, coefficient: SteadyQuantileCoefficient) -> float:
    if coefficient.constant is not None:
        return coefficient.constant
    assert coefficient.b is not None and coefficient.c is not None
    exponent = coefficient.b * (temperature - neutral + coefficient.c)
    # Clip to avoid overflow for out-of-calibration inputs.
    exponent = max(-700.0, min(700.0, exponent))
    return 4.0 * (1.0 - 2.0 / (1.0 + exp(exponent)))


def predict_steady_state(
    temperatures: Mapping[str, float],
    parameter_set: str = "2025",
) -> TSVPrediction:
    """Predict local and overall TSV under steady-state conditions.

    `temperatures` must contain all 11 lower_snake_case segment names in °C.
    `parameter_set` is `2025` or the revised steady-state coefficients from the
    2026 step-down paper's Appendix D (`2026_updated`).
    """
    validate_temperatures(temperatures)
    if parameter_set == "2025":
        coefficients = STEADY_2025
    elif parameter_set == "2026_updated":
        coefficients = STEADY_2026_UPDATED
    else:
        raise ValueError("parameter_set must be '2025' or '2026_updated'")

    quantile_keys = ("mean", "p10", "p90")
    local = {
        segment: {
            key: _evaluate(
                float(temperatures[segment]),
                NEUTRAL_SKIN_TEMPERATURE_C[segment],
                coefficients[segment][index],
            )
            for index, key in enumerate(quantile_keys)
        }
        for segment in SEGMENTS
    }
    return TSVPrediction(local=local, overall=weighted_overall_tsv(local))
