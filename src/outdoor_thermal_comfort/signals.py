"""Segment-weighted skin-temperature summary utilities."""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from .parameters import MEAN_SKIN_WEIGHTS, SEGMENTS
from .steady_state import validate_temperatures


def mean_skin_temperature(temperatures: Mapping[str, float]) -> float:
    """Calculate mean skin temperature from the seven published weighted sites."""
    validate_temperatures(temperatures)
    return sum(
        MEAN_SKIN_WEIGHTS[segment] * float(temperatures[segment])
        for segment in MEAN_SKIN_WEIGHTS
    )


def weighted_mean_skin_temperature_series(
    skin_temperatures: Mapping[str, np.ndarray],
) -> np.ndarray:
    """Return the mean-skin-temperature series from seven weighted segments."""
    missing = set(SEGMENTS) - set(skin_temperatures)
    if missing:
        raise ValueError(f"Missing skin-temperature series for: {', '.join(sorted(missing))}")
    return sum(
        MEAN_SKIN_WEIGHTS[segment] * np.asarray(skin_temperatures[segment], dtype=float)
        for segment in MEAN_SKIN_WEIGHTS
    )
