# Outdoor Thermal Comfort Model

A Python package scaffold for the published steady-state and dynamic parts of the physiology-based outdoor thermal sensation model. The package predicts local TSV for 11 body segments and derives overall TSV as a weighted average of the segment-level predictions.

This initial version contains the published equations and coefficients for:

- the steady-state model (Jiang et al., 2025);
- the step-up dynamic model (Jiang et al., 2026); and
- the step-down dynamic model (Jiang et al., 2026).

Non-uniform heating and cooling models are intentionally outside this first version.

## Install locally

```bash
python -m pip install -e .
```

## Model inputs and outputs

The steady-state function accepts the 11 segment skin temperatures at one time point. The time-series function accepts 11 synchronized, regularly sampled skin-temperature series and computes mean skin temperature from the seven weighted sites used in the paper.

The dynamic papers calculate the rates from 1 Hz temperature measurements, use a 30 s backward window, and classify the dynamic mode from a 30 s window. Because the exact filter settings are not specified in the published methods, the first implementation uses provisional, configurable defaults: an 11-sample, second-order Savitzky-Golay filter and an EWMA span of 10 samples. The smoothing parameters should be selected based on the characteristics of the raw data.

Each local segment returns `mean`, `p10`, and `p90`. Overall values are computed separately for each of these three statistics using the published segment weights. The p10-p90 interval is the model's predicted range.

## Formula overview

For a segment with fitted coefficients `B` and `C`, the original steady-state prediction is:

```text
TSV_i = 4 * (1 - 2 / (1 + exp(B * (Tsk_i - Tsk_neu_i + C))))
```

The step-up dynamic term is segment- and mode-specific. Its general form is `K1*dTsk_i/dt + K2*dTsk_m/dt + K3`; published fits omit terms where no coefficient was estimated. In the highly dynamic calf model both local and mean temperature rates are used. In the weakly dynamic step-up mode, the mean skin-temperature rate is used.

The step-down model uses the local skin-temperature rate in the fitted segment/mode equations. Its steady-state term also includes the optional Combined Sun and Wind Conditions Index (SWI) correction:

```text
SWI = (Tmrt - 12) / 52 - v / 4
TSV_i,steady = TSV_i,steady,original + k_i*SWI + b_i
```

The dynamic term is added to the corresponding steady-state mean, p10, and p90 values. Overall TSV is then computed using the published weighted average.

## Usage sketch

```python
from outdoor_thermal_comfort import predict_steady_state

temperatures = {
    "forehead": 35.2,
    "chest": 34.8,
    "abdomen": 34.9,
    "back": 34.7,
    "upper_arm": 35.0,
    "forearm": 35.3,
    "hand": 35.4,
    "thigh": 34.9,
    "calf": 35.2,
    "foot": 34.6,
    "neck": 35.0,
}

prediction = predict_steady_state(temperatures, parameter_set="2025")
print(prediction.local["forehead"]["mean"])
print(prediction.overall["p10"], prediction.overall["mean"], prediction.overall["p90"])
```

At each time point, a positive backward-window mean-skin-temperature rate selects step-up; a zero or negative rate selects step-down. Each segment is independently assigned a highly/weakly dynamic mode. Step-down SWI correction is enabled only when both mean radiant temperature and wind-speed series are supplied.

For time-series prediction, provide one equally sized list per segment:

```python
from outdoor_thermal_comfort import predict_time_series

skin_series = {segment: values for segment, values in your_11_segment_series.items()}
result = predict_time_series(skin_series, sample_interval_seconds=1.0)
prediction_at_index_40 = result.predictions[40]
```

Predictions are `None` until a complete 30 s model window is available. Each non-`None` entry contains the 11 local predictions and three overall values.

The thigh threshold for step-down is posture-dependent and defaults to `standing`, matching the step-down study's standing-condition coefficients. Set `posture="sitting"` to use the sitting threshold instead.

The calibration is for warm-biased outdoor conditions. The implementation does not yet reject data outside that domain automatically.

## References

- Jiang, Y., Xie, Y., Liang, H., Zhang, H., Goto, T., & Niu, J. (2025). Developing a physiological-parameter-based thermal sensation model for warm-biased outdoor settings: The steady-state part. *Sustainable Cities and Society, 118*, 106020.
- Jiang, Y., Xie, Y., Zhang, H., Lai, D., & Niu, J. (2026). Developing a physiological-parameter-based thermal sensation model for warm-biased outdoor settings: Step-up phase of the dynamic part. *Building and Environment, 287*, 113767.
- Jiang, Y., Xie, Y., Zhang, H., & Niu, J. (2026). Developing a physiological-parameter-based thermal sensation model for warm-biased outdoor settings: Step-down phase of the dynamic part. *Building and Environment, 297*, 114545.
 
