"""Whole-body TSV aggregation from local segment predictions."""

from __future__ import annotations

from collections.abc import Mapping

from .parameters import OVERALL_TSV_WEIGHTS

QUANTILES = ("mean", "p10", "p90")


def weighted_overall_tsv(local: Mapping[str, Mapping[str, float]]) -> dict[str, float]:
    """Return weighted whole-body mean, p10, and p90 TSV values."""
    denominator = sum(OVERALL_TSV_WEIGHTS.values())
    return {
        quantile: sum(
            OVERALL_TSV_WEIGHTS[segment] * local[segment][quantile]
            for segment in OVERALL_TSV_WEIGHTS
        ) / denominator
        for quantile in QUANTILES
    }
