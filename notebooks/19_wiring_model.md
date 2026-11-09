# Session 19: first wiring-model fit (v1822, auto-generated)

Numbers only; no interpretation (owner review pending).

## Setup

- **Targets:** 174 V1 23P neurons with >= 3 recorded presynaptic partners in the 693-neuron response set. Partners per target: median 14, range 3-45; 2594 partner edges, 28 of them from outside the V1 presynaptic pool (HVA partners; their shuffle replacements are drawn from the V1 pool, as specified).
- **Pool for shuffles:** 530 V1 usable presynaptic neurons (axon extended), cell type matched: 4P 256, 23P 171, 5P-IT 58, 5P-ET 20, 6P-IT 14, 6P-CT 10, 5P-NP 1.
- **Model:** z-scored responses (fit-clip mean and SD per neuron and signal); lag in {0, 1, 2} bins by 5-fold CV over the 90 fit clips (folds are whole clips); g, h, b by least squares; scored on the 6 test clips, bins 6-19 (14 per clip, 84 points). Unobserved input u = mean of all V1 usable neurons except the target and that model's partners (recomputed for every shuffle), at the same lag as x.
- **Ridge:** free weights on the real partners' responses (+ u in the second version); lag and penalty (alpha in 1e-2..1e5, 15 values) chosen jointly by the same CV. Independent of the weighting.
- **Score:** test r / sqrt(noise ceiling), noise ceiling = Spearman-Brown-corrected split-half r (odd vs. even of the 10 repeats) on the same test clips and bins. (Run 1 divided by the ceiling itself; rescored.) Medians and median paired differences over targets, with bootstrap 95% CIs (10000 resamples of targets). The binomial test treats targets as independent, although many share partners.
- **Matched shuffle bins (main):** 3 orientation bins (60 deg) x 2 x 2 RF-location bins (pool quantiles of readout_loc x, y) x 2 soma-distance bins (quantiles of target-to-pool distance), within cell type: the finest grid (>= 2 bins in every dimension; ties go to more orientation bins) with >= 5 candidates for >= 90% of partner edges. Edges per fallback level (n_ori, n_rf, n_dist): (3, 2, 2): 2358, (3, 2, 1): 85, (3, 1, 1): 117, (1, 1, 1): 34.
- **Matched shuffle bins (fine, sensitivity):** 6 orientation bins (30 deg) x 3 x 3 RF x 3 distance; edges per fallback level: (6, 3, 3): 816, (3, 2, 2): 1543, (3, 2, 1): 84, (3, 1, 1): 117, (1, 1, 1): 34.
- **Signal-correlation shuffle:** window per partner edge (+-, starting at 0.05, widened by 0.025 until >= 5 same-type candidates):
  - deconv: 0.9% of edges widened; median window 0.050, 90th pct 0.050, max 0.250.
  - deconv_resid: 1.0% of edges widened; median window 0.050, 90th pct 0.050, max 0.250.
  - fsub: 2.4% of edges widened; median window 0.050, 90th pct 0.050, max 0.275.
  - fsub_resid: 2.2% of edges widened; median window 0.050, 90th pct 0.050, max 0.300.
- Runtime 38 min.

Grid search for the main bins (fraction of partner edges with >= 5 candidates), frac >= 0.75:

|   n_ori |   n_rf |   n_dist |   cells |   frac_ge5 |   median_cand |
|--------:|-------:|---------:|--------:|-----------:|--------------:|
|       2 |      3 |        3 |      54 |      0.787 |             8 |
|       3 |      2 |        4 |      48 |      0.834 |            10 |
|       4 |      2 |        3 |      48 |      0.821 |             9 |
|       6 |      2 |        2 |      48 |      0.778 |             8 |
|       2 |      3 |        2 |      36 |      0.842 |            10 |
|       3 |      2 |        3 |      36 |      0.871 |            12 |
|       2 |      2 |        4 |      32 |      0.898 |            13 |
|       4 |      2 |        2 |      32 |      0.879 |            11 |
|       2 |      2 |        3 |      24 |      0.926 |            16 |
|       3 |      2 |        2 |      24 |      0.909 |            15 |
|       2 |      2 |        2 |      16 |      0.949 |            20 |

Noise ceiling (Spearman-Brown reliability), deconv: median 0.708, 1 targets <= 0 (dropped from scored statistics), 4 below 0.2.
Noise ceiling (Spearman-Brown reliability), deconv_resid: median 0.716, 1 targets <= 0 (dropped from scored statistics), 3 below 0.2.
Noise ceiling (Spearman-Brown reliability), fsub: median 0.785, 0 targets <= 0 (dropped from scored statistics), 2 below 0.2.
Noise ceiling (Spearman-Brown reliability), fsub_resid: median 0.799, 0 targets <= 0 (dropped from scored statistics), 2 below 0.2.

## deconv

**deconv, count weights** (n = 173 targets)

| median fraction of ceiling [95% CI] | wiring | wiring + unobserved |
|:--|:--|:--|
| real | 0.237 [0.177, 0.295] | 0.315 [0.271, 0.385] |
| degree shuffle | 0.135 [0.098, 0.169] | 0.311 [0.256, 0.381] |
| matched shuffle | 0.150 [0.115, 0.194] | 0.310 [0.265, 0.378] |
| matched shuffle, fine bins | 0.148 [0.118, 0.186] | 0.312 [0.260, 0.379] |
| signal-correlation shuffle | 0.177 [0.110, 0.216] | 0.308 [0.256, 0.385] |
| ridge (free weights) | 0.288 [0.227, 0.348] | 0.323 [0.284, 0.415] |
| unobserved input only |  | 0.321 [0.263, 0.378] |

| paired difference: real minus | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 0.069 [0.028, 0.101] | 0.005 [-0.001, 0.012] |
| matched shuffle | 0.046 [0.028, 0.086] | 0.007 [-0.000, 0.014] |
| matched shuffle, fine bins | 0.054 [0.013, 0.085] | 0.006 [0.001, 0.012] |
| signal-correlation shuffle | 0.030 [0.002, 0.065] | 0.007 [0.001, 0.011] |
| ridge (free weights) | -0.050 [-0.075, -0.030] | -0.028 [-0.048, -0.008] |
| *gap change, fine minus main bins* (matched minus matched-fine shuffle) | 0.001 [-0.004, 0.006] | 0.000 [-0.001, 0.001] |

| real > own shuffle 95th pct: k/n (fraction), one-sided binomial p vs. 0.05 | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 16/173 (0.09), p = 0.014 | 14/173 (0.08), p = 0.053 |
| matched shuffle | 15/173 (0.09), p = 0.028 | 15/173 (0.09), p = 0.028 |
| matched shuffle, fine bins | 14/173 (0.08), p = 0.053 | 14/173 (0.08), p = 0.053 |
| signal-correlation shuffle | 12/173 (0.07), p = 0.16 | 9/173 (0.05), p = 0.5 |

Lag chosen for real wiring (0/1/2 bins): wiring [114, 32, 28], wiring + unobserved [140, 20, 14].

**deconv, size weights** (n = 173 targets)

| median fraction of ceiling [95% CI] | wiring | wiring + unobserved |
|:--|:--|:--|
| real | 0.196 [0.137, 0.274] | 0.345 [0.288, 0.406] |
| degree shuffle | 0.102 [0.080, 0.120] | 0.313 [0.254, 0.379] |
| matched shuffle | 0.126 [0.101, 0.150] | 0.321 [0.256, 0.387] |
| matched shuffle, fine bins | 0.131 [0.093, 0.161] | 0.317 [0.253, 0.378] |
| signal-correlation shuffle | 0.154 [0.103, 0.181] | 0.325 [0.247, 0.389] |
| ridge (free weights) | 0.288 [0.227, 0.348] | 0.323 [0.284, 0.415] |
| unobserved input only |  | 0.321 [0.263, 0.378] |

| paired difference: real minus | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 0.060 [0.026, 0.131] | 0.005 [-0.000, 0.008] |
| matched shuffle | 0.057 [0.017, 0.093] | 0.006 [0.003, 0.012] |
| matched shuffle, fine bins | 0.069 [0.008, 0.098] | 0.005 [0.001, 0.012] |
| signal-correlation shuffle | 0.047 [0.001, 0.075] | 0.004 [0.001, 0.010] |
| ridge (free weights) | -0.065 [-0.120, -0.034] | -0.030 [-0.050, -0.006] |
| *gap change, fine minus main bins* (matched minus matched-fine shuffle) | -0.001 [-0.004, 0.005] | 0.001 [-0.001, 0.002] |

| real > own shuffle 95th pct: k/n (fraction), one-sided binomial p vs. 0.05 | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 16/173 (0.09), p = 0.014 | 18/173 (0.10), p = 0.0028 |
| matched shuffle | 9/173 (0.05), p = 0.5 | 9/173 (0.05), p = 0.5 |
| matched shuffle, fine bins | 11/173 (0.06), p = 0.25 | 10/173 (0.06), p = 0.37 |
| signal-correlation shuffle | 11/173 (0.06), p = 0.25 | 8/173 (0.05), p = 0.64 |

Lag chosen for real wiring (0/1/2 bins): wiring [92, 35, 47], wiring + unobserved [140, 19, 15].

## deconv_resid

**deconv_resid, count weights** (n = 173 targets)

| median fraction of ceiling [95% CI] | wiring | wiring + unobserved |
|:--|:--|:--|
| real | 0.218 [0.162, 0.297] | 0.307 [0.257, 0.383] |
| degree shuffle | 0.126 [0.103, 0.162] | 0.311 [0.242, 0.362] |
| matched shuffle | 0.144 [0.106, 0.172] | 0.295 [0.244, 0.360] |
| matched shuffle, fine bins | 0.144 [0.113, 0.184] | 0.297 [0.249, 0.365] |
| signal-correlation shuffle | 0.161 [0.106, 0.208] | 0.307 [0.245, 0.369] |
| ridge (free weights) | 0.268 [0.211, 0.337] | 0.313 [0.262, 0.407] |
| unobserved input only |  | 0.319 [0.260, 0.372] |

| paired difference: real minus | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 0.060 [0.029, 0.098] | 0.003 [0.001, 0.009] |
| matched shuffle | 0.040 [0.009, 0.071] | 0.005 [0.001, 0.012] |
| matched shuffle, fine bins | 0.037 [0.008, 0.081] | 0.006 [0.002, 0.011] |
| signal-correlation shuffle | 0.029 [0.005, 0.052] | 0.005 [-0.000, 0.009] |
| ridge (free weights) | -0.054 [-0.084, -0.041] | -0.032 [-0.051, -0.007] |
| *gap change, fine minus main bins* (matched minus matched-fine shuffle) | 0.000 [-0.004, 0.006] | 0.001 [-0.001, 0.001] |

| real > own shuffle 95th pct: k/n (fraction), one-sided binomial p vs. 0.05 | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 21/173 (0.12), p = 0.00017 | 16/173 (0.09), p = 0.014 |
| matched shuffle | 19/173 (0.11), p = 0.0011 | 18/173 (0.10), p = 0.0028 |
| matched shuffle, fine bins | 17/173 (0.10), p = 0.0063 | 13/173 (0.08), p = 0.095 |
| signal-correlation shuffle | 16/173 (0.09), p = 0.014 | 9/173 (0.05), p = 0.5 |

Lag chosen for real wiring (0/1/2 bins): wiring [112, 33, 29], wiring + unobserved [141, 19, 14].

**deconv_resid, size weights** (n = 173 targets)

| median fraction of ceiling [95% CI] | wiring | wiring + unobserved |
|:--|:--|:--|
| real | 0.193 [0.131, 0.259] | 0.326 [0.270, 0.396] |
| degree shuffle | 0.096 [0.079, 0.119] | 0.309 [0.243, 0.361] |
| matched shuffle | 0.117 [0.097, 0.149] | 0.302 [0.253, 0.369] |
| matched shuffle, fine bins | 0.121 [0.091, 0.154] | 0.303 [0.252, 0.359] |
| signal-correlation shuffle | 0.138 [0.100, 0.181] | 0.307 [0.250, 0.366] |
| ridge (free weights) | 0.268 [0.211, 0.337] | 0.313 [0.262, 0.407] |
| unobserved input only |  | 0.319 [0.260, 0.372] |

| paired difference: real minus | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 0.059 [0.017, 0.137] | 0.004 [-0.001, 0.008] |
| matched shuffle | 0.063 [0.006, 0.091] | 0.006 [0.001, 0.012] |
| matched shuffle, fine bins | 0.064 [0.005, 0.095] | 0.005 [0.000, 0.011] |
| signal-correlation shuffle | 0.021 [-0.010, 0.079] | 0.005 [0.000, 0.012] |
| ridge (free weights) | -0.075 [-0.113, -0.046] | -0.029 [-0.054, -0.004] |
| *gap change, fine minus main bins* (matched minus matched-fine shuffle) | 0.002 [-0.003, 0.006] | 0.000 [-0.001, 0.001] |

| real > own shuffle 95th pct: k/n (fraction), one-sided binomial p vs. 0.05 | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 13/173 (0.08), p = 0.095 | 16/173 (0.09), p = 0.014 |
| matched shuffle | 8/173 (0.05), p = 0.64 | 9/173 (0.05), p = 0.5 |
| matched shuffle, fine bins | 9/173 (0.05), p = 0.5 | 11/173 (0.06), p = 0.25 |
| signal-correlation shuffle | 7/173 (0.04), p = 0.77 | 5/173 (0.03), p = 0.94 |

Lag chosen for real wiring (0/1/2 bins): wiring [95, 35, 44], wiring + unobserved [141, 18, 15].

## fsub (sensitivity)

**fsub, count weights** (n = 174 targets)

| median fraction of ceiling [95% CI] | wiring | wiring + unobserved |
|:--|:--|:--|
| real | 0.318 [0.239, 0.398] | 0.428 [0.325, 0.539] |
| degree shuffle | 0.178 [0.120, 0.217] | 0.395 [0.318, 0.471] |
| matched shuffle | 0.206 [0.138, 0.270] | 0.400 [0.321, 0.460] |
| matched shuffle, fine bins | 0.205 [0.138, 0.267] | 0.406 [0.320, 0.461] |
| signal-correlation shuffle | 0.257 [0.189, 0.353] | 0.392 [0.294, 0.464] |
| ridge (free weights) | 0.353 [0.295, 0.464] | 0.430 [0.345, 0.532] |
| unobserved input only |  | 0.423 [0.328, 0.497] |

| paired difference: real minus | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 0.097 [0.038, 0.135] | 0.009 [-0.001, 0.019] |
| matched shuffle | 0.068 [0.003, 0.122] | 0.009 [-0.001, 0.018] |
| matched shuffle, fine bins | 0.060 [0.007, 0.097] | 0.011 [0.003, 0.017] |
| signal-correlation shuffle | 0.030 [0.001, 0.068] | 0.012 [0.004, 0.023] |
| ridge (free weights) | -0.061 [-0.090, -0.009] | -0.010 [-0.046, 0.024] |
| *gap change, fine minus main bins* (matched minus matched-fine shuffle) | -0.001 [-0.007, 0.006] | 0.001 [-0.000, 0.003] |

| real > own shuffle 95th pct: k/n (fraction), one-sided binomial p vs. 0.05 | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 12/174 (0.07), p = 0.16 | 14/174 (0.08), p = 0.055 |
| matched shuffle | 11/174 (0.06), p = 0.26 | 9/174 (0.05), p = 0.51 |
| matched shuffle, fine bins | 12/174 (0.07), p = 0.16 | 13/174 (0.07), p = 0.098 |
| signal-correlation shuffle | 8/174 (0.05), p = 0.65 | 9/174 (0.05), p = 0.51 |

Lag chosen for real wiring (0/1/2 bins): wiring [116, 23, 35], wiring + unobserved [122, 26, 26].

**fsub, size weights** (n = 174 targets)

| median fraction of ceiling [95% CI] | wiring | wiring + unobserved |
|:--|:--|:--|
| real | 0.271 [0.147, 0.346] | 0.435 [0.359, 0.561] |
| degree shuffle | 0.123 [0.102, 0.175] | 0.392 [0.321, 0.468] |
| matched shuffle | 0.132 [0.096, 0.215] | 0.411 [0.298, 0.472] |
| matched shuffle, fine bins | 0.145 [0.123, 0.205] | 0.398 [0.284, 0.486] |
| signal-correlation shuffle | 0.226 [0.190, 0.311] | 0.393 [0.293, 0.466] |
| ridge (free weights) | 0.353 [0.292, 0.464] | 0.430 [0.345, 0.531] |
| unobserved input only |  | 0.423 [0.328, 0.500] |

| paired difference: real minus | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 0.095 [0.006, 0.166] | 0.011 [-0.001, 0.025] |
| matched shuffle | 0.068 [-0.012, 0.120] | 0.012 [0.001, 0.020] |
| matched shuffle, fine bins | 0.072 [-0.013, 0.113] | 0.011 [0.000, 0.023] |
| signal-correlation shuffle | 0.039 [-0.008, 0.069] | 0.010 [0.002, 0.017] |
| ridge (free weights) | -0.083 [-0.118, -0.036] | -0.010 [-0.047, 0.029] |
| *gap change, fine minus main bins* (matched minus matched-fine shuffle) | 0.001 [-0.005, 0.010] | 0.002 [0.001, 0.004] |

| real > own shuffle 95th pct: k/n (fraction), one-sided binomial p vs. 0.05 | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 18/174 (0.10), p = 0.0029 | 20/174 (0.11), p = 0.00048 |
| matched shuffle | 11/174 (0.06), p = 0.26 | 16/174 (0.09), p = 0.014 |
| matched shuffle, fine bins | 11/174 (0.06), p = 0.26 | 22/174 (0.13), p = 6.5e-05 |
| signal-correlation shuffle | 12/174 (0.07), p = 0.16 | 16/174 (0.09), p = 0.014 |

Lag chosen for real wiring (0/1/2 bins): wiring [109, 21, 44], wiring + unobserved [122, 33, 19].

## fsub_resid (sensitivity)

**fsub_resid, count weights** (n = 174 targets)

| median fraction of ceiling [95% CI] | wiring | wiring + unobserved |
|:--|:--|:--|
| real | 0.312 [0.224, 0.385] | 0.431 [0.315, 0.524] |
| degree shuffle | 0.173 [0.115, 0.211] | 0.375 [0.302, 0.463] |
| matched shuffle | 0.205 [0.135, 0.259] | 0.391 [0.310, 0.462] |
| matched shuffle, fine bins | 0.203 [0.135, 0.266] | 0.389 [0.309, 0.470] |
| signal-correlation shuffle | 0.242 [0.184, 0.352] | 0.385 [0.279, 0.457] |
| ridge (free weights) | 0.363 [0.294, 0.456] | 0.417 [0.353, 0.517] |
| unobserved input only |  | 0.403 [0.314, 0.505] |

| paired difference: real minus | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 0.091 [0.048, 0.128] | 0.009 [0.001, 0.020] |
| matched shuffle | 0.065 [0.010, 0.104] | 0.010 [0.001, 0.019] |
| matched shuffle, fine bins | 0.055 [0.004, 0.105] | 0.012 [0.004, 0.020] |
| signal-correlation shuffle | 0.041 [-0.001, 0.074] | 0.013 [0.005, 0.021] |
| ridge (free weights) | -0.055 [-0.096, -0.003] | -0.008 [-0.049, 0.024] |
| *gap change, fine minus main bins* (matched minus matched-fine shuffle) | -0.001 [-0.007, 0.005] | 0.001 [-0.001, 0.004] |

| real > own shuffle 95th pct: k/n (fraction), one-sided binomial p vs. 0.05 | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 12/174 (0.07), p = 0.16 | 13/174 (0.07), p = 0.098 |
| matched shuffle | 12/174 (0.07), p = 0.16 | 11/174 (0.06), p = 0.26 |
| matched shuffle, fine bins | 14/174 (0.08), p = 0.055 | 14/174 (0.08), p = 0.055 |
| signal-correlation shuffle | 11/174 (0.06), p = 0.26 | 11/174 (0.06), p = 0.26 |

Lag chosen for real wiring (0/1/2 bins): wiring [114, 25, 35], wiring + unobserved [122, 25, 27].

**fsub_resid, size weights** (n = 174 targets)

| median fraction of ceiling [95% CI] | wiring | wiring + unobserved |
|:--|:--|:--|
| real | 0.273 [0.108, 0.361] | 0.447 [0.343, 0.550] |
| degree shuffle | 0.123 [0.098, 0.173] | 0.377 [0.310, 0.457] |
| matched shuffle | 0.124 [0.090, 0.214] | 0.394 [0.304, 0.467] |
| matched shuffle, fine bins | 0.146 [0.115, 0.202] | 0.389 [0.283, 0.461] |
| signal-correlation shuffle | 0.214 [0.180, 0.307] | 0.384 [0.285, 0.457] |
| ridge (free weights) | 0.363 [0.301, 0.453] | 0.417 [0.353, 0.517] |
| unobserved input only |  | 0.403 [0.314, 0.505] |

| paired difference: real minus | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 0.082 [-0.001, 0.173] | 0.009 [-0.001, 0.018] |
| matched shuffle | 0.062 [-0.022, 0.109] | 0.010 [0.001, 0.022] |
| matched shuffle, fine bins | 0.059 [-0.031, 0.111] | 0.007 [0.000, 0.021] |
| signal-correlation shuffle | 0.025 [-0.044, 0.069] | 0.008 [-0.003, 0.020] |
| ridge (free weights) | -0.080 [-0.125, -0.033] | -0.009 [-0.043, 0.028] |
| *gap change, fine minus main bins* (matched minus matched-fine shuffle) | 0.001 [-0.005, 0.010] | 0.002 [0.001, 0.005] |

| real > own shuffle 95th pct: k/n (fraction), one-sided binomial p vs. 0.05 | wiring | wiring + unobserved |
|:--|:--|:--|
| degree shuffle | 17/174 (0.10), p = 0.0067 | 19/174 (0.11), p = 0.0012 |
| matched shuffle | 14/174 (0.08), p = 0.055 | 17/174 (0.10), p = 0.0067 |
| matched shuffle, fine bins | 14/174 (0.08), p = 0.055 | 22/174 (0.13), p = 6.5e-05 |
| signal-correlation shuffle | 17/174 (0.10), p = 0.0067 | 18/174 (0.10), p = 0.0029 |

Lag chosen for real wiring (0/1/2 bins): wiring [106, 25, 43], wiring + unobserved [119, 35, 20].

## Figure

`figures/19_wiring_model.png`: per-target real vs. matched-shuffle score (count weights) and medians with 95% CIs, for deconv and deconv_resid. Fine-bin matched shuffle is in the tables only.

