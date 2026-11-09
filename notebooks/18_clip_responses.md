# Session 18: clip responses from the NWB files (v1822, auto-generated)

Neurons: 693 in 13 scan(s) (454 with a V1 23P core-model role). Shared clips: 96 (6 x 10 repeats = test, 90 x 2 = fit). Bins of 0.5 s; **bins 0-3 (the first 2 s of every clip) are dropped from fit and test**: clips run back to back, so those bins mix the previous clip's response with the onset transient. Kept: bins 4-19 (16 per clip).

Signals: `deconv` = OASIS AR(1) (oasis-deconv package, lambda = 0, tau = 1.25 s) on `fsub` = fluorescence minus a maximin baseline (60 s). Deconvolved is primary, fluorescence the sensitivity signal. `*_resid` = minus the neuron's mean over the 90 fit clips in each bin (removes the clip-invariant time course); models are scored on both versions.

## unit_id -> trace row

Soma point stored in the NWB at the mapped row vs. manual-coreg nucleus point: 331 neurons with a stored point, median 0.09 um, 329 within 5 um. 362 neurons have no stored point.

Mismatches > 5 um (excluded if they have a core-model role):

|            root_id |   session |   scan_idx |   unit_id |   soma_dist_um | cell_type   | area   | role    |   n_v1_23p_targets | excluded   |
|-------------------:|----------:|-----------:|----------:|---------------:|:------------|:-------|:--------|-------------------:|:-----------|
| 864691135463695429 |         4 |          7 |      3899 |           11.1 | 23P         | HVA    | none    |                  0 | False      |
| 864691135720638769 |         4 |          7 |      3335 |           19.6 | 23P         | HVA    | none    |                  0 | False      |
| 864691135465100189 |         7 |          3 |      5156 |            7.7 | 4P          | V1     | partner |                  7 | True       |

## Stimulus locking (10-repeat clips, Spearman-Brown split-half reliability, kept bins)

| signal | median [IQR] | fraction > 0.3 |
|:--|:--|--:|
| deconvolved | 0.73 [0.60, 0.84] | 0.98 |
| deconvolved, clip-shuffled | -0.11 [-0.16, -0.04] | 0.00 |
| deconvolved, de-meaned | 0.74 [0.61, 0.85] | 0.98 |
| deconvolved, de-meaned, clip-shuffled | -0.07 [-0.14, 0.02] | 0.00 |
| fluorescence | 0.82 [0.71, 0.91] | 0.98 |
| fluorescence, de-meaned | 0.83 [0.71, 0.91] | 0.99 |

Spearman correlation of deconvolved reliability with the digital-twin cc_max: 0.73 (n = 693).

<!-- hand-written notes below are kept on rerun -->

## Notes (2026-11-09)

- **Deconvolver swap.** The first pull used a numpy implementation of OASIS AR(1); it was replaced by the
  `oasis-deconv` package (0.3.2, `oasisAR1`, lambda = 0, s_min = 0). On the same raw traces the two agree to machine
  precision (max abs difference 1e-13 over 3.3 M trial-bins), so split-half reliability is unchanged: median 0.731 under
  both on the earlier 20-bin, 694-neuron setup.
- **Onset bins dropped.** Bins 0-3 (first 2 s of each clip) are excluded from fit and test for every model and signal.
  With them dropped, the clip-invariant time course is negligible: the cross-clip control is below zero even without
  de-meaning.
- **Control fixed.** The first pull's clip-shuffled control permuted clip identity independently per repeat. With only
  6 clips the odd and even halves often held the same clip, which inflated it (medians 0.15-0.23). The control now
  correlates one clip's odd-repeat mean with a *different* clip's even-repeat mean (all 5 cyclic shifts, averaged).
  Expected value is slightly negative, because the clips share a mean.
- **Exclusion.** Of the 3 neurons whose NWB soma point is > 5 um from the coregistered nucleus, only the V1 4P
  864691135465100189 (7.7 um; presynaptic to 7 V1 23P targets) has a core-model role, so it is excluded: 693 neurons
  remain. The two HVA 23P neurons (11.1 and 19.6 um, no V1 23P role) are kept and flagged here.
