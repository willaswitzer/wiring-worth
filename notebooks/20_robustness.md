# Session 20: robustness of the session-19 gaps (v1822, auto-generated)

Numbers only; no interpretation (owner review pending).

## 1. Cluster bootstrap

Partner clusters: targets linked by shared recorded partners form 1 connected component(s) (174 targets, 427 partners; 84% of partners contact > 1 target, up to 27). Resampling partner clusters would resample the whole data set, so the fallback is used: resample the targets' scans. 12 scans hold targets (4-7: 25, 5-6: 3, 5-7: 5, 6-2: 9, 6-4: 26, 6-6: 21, 6-7: 11, 7-3: 6, 7-5: 3, 8-5: 13, 9-4: 35, 9-6: 17 targets). The statistic is the median per-target gap over the pooled targets; 10000 draws. With 12 unequal clusters the percentile CI is coarse. Scan clustering does not capture partners shared across scans.

| signal | weights | gap: real minus | version | median | target bootstrap 95% CI | scan bootstrap 95% CI | CI width ratio (scan / target) |
|:--|:--|:--|:--|--:|:--|:--|--:|
| deconv | count | matched shuffle | wiring | 0.046 | [0.026, 0.086] | [0.026, 0.082] | 0.93 |
| deconv | count | matched shuffle | wiring + unobserved | 0.007 | [-0.000, 0.014] | [0.001, 0.012] | 0.77 |
| deconv | count | signal-correlation shuffle | wiring | 0.030 | [0.002, 0.065] | [0.002, 0.074] | 1.14 |
| deconv | count | signal-correlation shuffle | wiring + unobserved | 0.007 | [0.001, 0.010] | [0.002, 0.009] | 0.78 |
| deconv | size | matched shuffle | wiring | 0.057 | [0.017, 0.093] | [0.023, 0.093] | 0.92 |
| deconv | size | matched shuffle | wiring + unobserved | 0.006 | [0.003, 0.012] | [0.003, 0.012] | 0.95 |
| deconv | size | signal-correlation shuffle | wiring | 0.047 | [0.001, 0.075] | [0.008, 0.070] | 0.84 |
| deconv | size | signal-correlation shuffle | wiring + unobserved | 0.004 | [0.001, 0.010] | [0.001, 0.009] | 0.90 |
| deconv_resid | count | matched shuffle | wiring | 0.040 | [0.009, 0.071] | [0.008, 0.076] | 1.10 |
| deconv_resid | count | matched shuffle | wiring + unobserved | 0.005 | [0.001, 0.012] | [0.002, 0.010] | 0.79 |
| deconv_resid | count | signal-correlation shuffle | wiring | 0.029 | [0.005, 0.052] | [0.008, 0.053] | 0.97 |
| deconv_resid | count | signal-correlation shuffle | wiring + unobserved | 0.005 | [-0.000, 0.009] | [0.002, 0.008] | 0.58 |
| deconv_resid | size | matched shuffle | wiring | 0.063 | [0.006, 0.091] | [0.015, 0.087] | 0.84 |
| deconv_resid | size | matched shuffle | wiring + unobserved | 0.006 | [0.001, 0.012] | [0.003, 0.011] | 0.76 |
| deconv_resid | size | signal-correlation shuffle | wiring | 0.021 | [-0.010, 0.079] | [-0.002, 0.073] | 0.84 |
| deconv_resid | size | signal-correlation shuffle | wiring + unobserved | 0.005 | [0.000, 0.012] | [0.003, 0.012] | 0.75 |

## 2. Dose-response (deconv, count weights)

Gap = real minus signal-correlation shuffle, fraction of ceiling. Separate simple OLS regressions on the number of recorded partners and on the summed synapse count from recorded partners. Slope CIs: bootstrap over targets and over scans (10000 draws each).

| version | predictor | n | slope (gap per unit) | target bootstrap 95% CI | scan bootstrap 95% CI |
|:--|:--|--:|--:|:--|:--|
| wiring | recorded partners | 173 | 0.0005 | [-0.0025, 0.0036] | [-0.0013, 0.0033] |
| wiring | summed synapse count | 173 | 0.0006 | [-0.0020, 0.0033] | [-0.0008, 0.0031] |
| wiring + unobserved | recorded partners | 173 | 0.0010 | [-0.0004, 0.0025] | [-0.0005, 0.0023] |
| wiring + unobserved | summed synapse count | 173 | 0.0010 | [-0.0002, 0.0025] | [-0.0004, 0.0022] |

Recorded partners per target: median 15, range 3-45; summed synapse count: median 17, range 3-51; Pearson r between the two predictors 0.99.

Binned median gap by recorded-partner count (sextiles):

| partners | n | median gap, wiring | median gap, wiring + unobserved |
|:--|--:|--:|--:|
| (2.999, 6.0] | 36 | 0.018 | 0.005 |
| (6.0, 10.333] | 22 | -0.004 | 0.006 |
| (10.333, 15.0] | 30 | 0.006 | 0.001 |
| (15.0, 19.0] | 34 | 0.027 | 0.009 |
| (19.0, 23.0] | 23 | 0.047 | 0.007 |
| (23.0, 45.0] | 28 | 0.068 | 0.008 |

## Figure

`figures/20_dose_response.png`: per-target gap vs. recorded-partner count, with binned medians (sextiles of partner count), for both model versions.

