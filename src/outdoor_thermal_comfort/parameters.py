"""Published coefficients and constants for the outdoor TSV model."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping


SEGMENTS = (
    "forehead",
    "chest",
    "abdomen",
    "back",
    "upper_arm",
    "forearm",
    "hand",
    "thigh",
    "calf",
    "foot",
    "neck",
)

# Neutral skin temperatures reported in Jiang et al. (2025), Table 6.
NEUTRAL_SKIN_TEMPERATURE_C = {
    "forehead": 34.90,
    "chest": 34.75,
    "abdomen": 34.81,
    "back": 34.93,
    "upper_arm": 33.94,
    "forearm": 33.96,
    "hand": 34.04,
    "thigh": 34.35,
    "calf": 33.15,
    "foot": 34.97,
    "neck": 34.47,
}


@dataclass(frozen=True)
class SteadyQuantileCoefficient:
    b: float | None = None
    c: float | None = None
    constant: float | None = None


# (mean, p10, p90), Jiang et al. (2025), Table 7.
STEADY_2025: Mapping[str, tuple[SteadyQuantileCoefficient, ...]] = {
    "forehead": (SteadyQuantileCoefficient(.16, 7.45), SteadyQuantileCoefficient(.07, 4.18), SteadyQuantileCoefficient(.58, 5.09)),
    "chest": (SteadyQuantileCoefficient(.29, 3.83), SteadyQuantileCoefficient(.33, .69), SteadyQuantileCoefficient(1.05, 2.61)),
    "abdomen": (SteadyQuantileCoefficient(.23, 5.29), SteadyQuantileCoefficient(.18, 2.25), SteadyQuantileCoefficient(.54, 4.38)),
    "back": (SteadyQuantileCoefficient(.21, 5.54), SteadyQuantileCoefficient(.18, 1.54), SteadyQuantileCoefficient(.37, 7.05)),
    "upper_arm": (SteadyQuantileCoefficient(.25, 3.58), SteadyQuantileCoefficient(.22, -.14), SteadyQuantileCoefficient(.49, 4.51)),
    "forearm": (SteadyQuantileCoefficient(.40, 1.89), SteadyQuantileCoefficient(.42, -.48), SteadyQuantileCoefficient(.76, 2.55)),
    "hand": (SteadyQuantileCoefficient(.34, 2.34), SteadyQuantileCoefficient(.51, -.58), SteadyQuantileCoefficient(.50, 4.75)),
    "thigh": (SteadyQuantileCoefficient(.40, 1.63), SteadyQuantileCoefficient(.39, -.45), SteadyQuantileCoefficient(.83, 1.90)),
    "calf": (SteadyQuantileCoefficient(.26, 3.07), SteadyQuantileCoefficient(.18, -.43), SteadyQuantileCoefficient(.63, 3.30)),
    "foot": (SteadyQuantileCoefficient(constant=2.06), SteadyQuantileCoefficient(constant=.41), SteadyQuantileCoefficient(constant=3.47)),
    "neck": (SteadyQuantileCoefficient(constant=2.22), SteadyQuantileCoefficient(constant=.58), SteadyQuantileCoefficient(constant=3.57)),
}

# Updated steady-state coefficients reported in Jiang et al. (2026), Appendix D.
STEADY_2026_UPDATED: Mapping[str, tuple[SteadyQuantileCoefficient, ...]] = {
    "forehead": STEADY_2025["forehead"],
    "chest": STEADY_2025["chest"],
    "abdomen": (SteadyQuantileCoefficient(.24, 3.11), SteadyQuantileCoefficient(.32, -.74), SteadyQuantileCoefficient(.27, 8.34)),
    "back": STEADY_2025["back"],
    "upper_arm": STEADY_2025["upper_arm"],
    "forearm": STEADY_2025["forearm"],
    "hand": STEADY_2025["hand"],
    "thigh": STEADY_2025["thigh"],
    "calf": STEADY_2025["calf"],
    "foot": (SteadyQuantileCoefficient(.36, 1.49), SteadyQuantileCoefficient(.38, -1.18), SteadyQuantileCoefficient(.47, 3.80)),
    "neck": (SteadyQuantileCoefficient(.29, 2.01), SteadyQuantileCoefficient(.34, -1.15), SteadyQuantileCoefficient(.34, 5.91)),
}

# Weights used to calculate mean skin temperature from seven sites (Hardy et al., 1938).
MEAN_SKIN_WEIGHTS = {
    "forehead": .07,
    "abdomen": .35,
    "forearm": .14,
    "hand": .05,
    "thigh": .19,
    "calf": .13,
    "foot": .07,
}

# Whole-body TSV weights, Jiang et al. (2025), Table 10.
OVERALL_TSV_WEIGHTS = {
    "forehead": .48,
    "chest": .30,
    "abdomen": .30,
    "back": .45,
    "upper_arm": .85,
    "forearm": .50,
    "hand": .53,
    "thigh": .65,
    "calf": .76,
    "foot": .62,
    "neck": .42,
}


@dataclass(frozen=True)
class DynamicCoefficient:
    k1_local: float | None = None
    k2_mean: float | None = None
    k3: float = 0.0


# Step-up thresholds, Jiang et al. (2026), Table 7 (°C/s).
STEP_UP_THRESHOLDS = {
    "forehead": .00176,
    "chest": .00152,
    "abdomen": .00141,
    "back": .00201,
    "upper_arm": .00179,
    "forearm": .00209,
    "hand": .00244,
    "thigh": .00356,
    "calf": .00179,
    "foot": .00137,
    "neck": .00188,
}

# (highly-dynamic, weakly-dynamic), Jiang et al. (2026), Tables 8 and 9.
STEP_UP_COEFFICIENTS = {
    "forehead": (DynamicCoefficient(k1_local=56.12, k3=-.72), DynamicCoefficient(k2_mean=166.92, k3=-.84)),
    "chest": (DynamicCoefficient(k1_local=53.05, k3=-.40), DynamicCoefficient(k2_mean=190.66, k3=-.66)),
    "abdomen": (DynamicCoefficient(k1_local=78.15, k3=-.37), DynamicCoefficient(k2_mean=120.04, k3=-.67)),
    "back": (DynamicCoefficient(k1_local=53.96, k3=-.41), DynamicCoefficient(k2_mean=173.81, k3=-.63)),
    "upper_arm": (DynamicCoefficient(k1_local=66.65, k3=-.24), DynamicCoefficient(k2_mean=412.62, k3=-.76)),
    "forearm": (DynamicCoefficient(k1_local=30.39, k3=.05), DynamicCoefficient(k2_mean=545.60, k3=-.64)),
    "hand": (DynamicCoefficient(k1_local=64.19, k3=-.13), DynamicCoefficient(k2_mean=220.51, k3=-.34)),
    "thigh": (DynamicCoefficient(k3=.16), DynamicCoefficient(k3=.07)),
    "calf": (DynamicCoefficient(k1_local=17.25, k2_mean=67.83, k3=-.39), DynamicCoefficient(k2_mean=264.54, k3=-.48)),
    "foot": (DynamicCoefficient(k1_local=12.51, k3=-.15), DynamicCoefficient(k2_mean=73.95, k3=-.42)),
    "neck": (DynamicCoefficient(k1_local=38.65, k3=-.58), DynamicCoefficient(k2_mean=126.67, k3=-.65)),
}

# Step-down critical values, Jiang et al. (2026), Appendix E (°C/s).
STEP_DOWN_THRESHOLDS = {
    "forehead": .00216,
    "chest": .00123,
    "abdomen": .00122,
    "back": .00125,
    "upper_arm": .00153,
    "forearm": .00186,
    "hand": .00272,
    "thigh_sitting": .00356,
    "thigh_standing": .00118,
    "calf": .00151,
    "foot": .00095,
    "neck": .00281,
}

# (highly-dynamic, weakly-dynamic), Jiang et al. (2026), Tables 6 and 7.
STEP_DOWN_COEFFICIENTS = {
    "forehead": (DynamicCoefficient(k1_local=100.94, k3=-.22), DynamicCoefficient(k3=-.83)),
    "chest": (DynamicCoefficient(k1_local=211.26, k3=-.50), DynamicCoefficient(k1_local=267.86, k3=-.78)),
    "abdomen": (DynamicCoefficient(k1_local=240.27, k3=.11), DynamicCoefficient(k3=-.55)),
    "back": (DynamicCoefficient(k1_local=179.18, k3=-.10), DynamicCoefficient(k1_local=587.04, k3=-.34)),
    "upper_arm": (DynamicCoefficient(k1_local=240.22, k3=-.34), DynamicCoefficient(k3=-.96)),
    "forearm": (DynamicCoefficient(k1_local=155.81, k3=-.40), DynamicCoefficient(k3=-1.00)),
    "hand": (DynamicCoefficient(k3=-.61), DynamicCoefficient(k3=-.80)),
    "thigh": (DynamicCoefficient(k1_local=120.18, k3=-.34), DynamicCoefficient(k3=-.45)),
    "calf": (DynamicCoefficient(k1_local=100.95, k3=-.76), DynamicCoefficient(k3=-1.02)),
    "foot": (DynamicCoefficient(k1_local=167.37, k3=-.67), DynamicCoefficient(k1_local=447.28, k3=-.37)),
    "neck": (DynamicCoefficient(k3=.04), DynamicCoefficient(k3=-.49)),
}

# SWI correction coefficients (k, b), Jiang et al. (2026), Table 3.
SWI_CORRECTION = {
    "forehead": (.87, -.49),
    "chest": (.68, -.48),
    "abdomen": (.41, -.17),
    "back": (.74, -.44),
    "upper_arm": (.54, -.33),
    "forearm": (.40, -.27),
    "hand": (.42, -.29),
    "thigh": (.21, -.06),
    "calf": (.55, -.37),
    "foot": (.35, -.06),
    "neck": (.51, -.09),
}
