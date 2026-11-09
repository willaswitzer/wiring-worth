# CLAUDE.md

## Context

Secondary research project on the MICrONS dataset (mouse visual cortex: an EM connectome co-registered with two-photon
calcium imaging). Connectome access through `caveclient`, datastack `minnie65_public`. Solo project, a few hours a week;
the owner communicates briefly and expects Claude to drive with concrete outputs (code, analyses, text).

Question: how much of a cortical neuron's activity can be predicted from its wiring alone? Two linked parts, written up
as **one paper** (decided 2026-11-09: no separate January preprint; the internship timeline does not matter):

1. **Completeness (largely done, sessions 1-15).** How reconstruction completeness biases inferred wiring rules
   (like-to-like, cell-type target preference): complete axons vs. distance truncation vs. random synapse loss vs. the
   real proofreading history. Results in `notebooks/*_results.md` and `notebooks/1[2-5]_*.md`. Treat these as frozen
   unless a new finding forces a revision; note any such change explicitly.
2. **Core model (current work, session 16+).** Predict each neuron's stimulus response from a wiring-weighted sum of
   its recorded, proofread presynaptic partners' responses, w from (a) synapse count and (b) summed synapse size.
   Per-neuron gain, bias, lag and an unobserved-input term. Stretch, only if the real-minus-shuffled gap is nonzero:
   a Lappalainen-style dynamical model with fixed connectome weights.

The dataset changes over time, so never assume table names or version numbers. Query the server, and check against
https://tutorial.microns-explorer.org when unsure.

## Core-model decisions (2026-11-09)

- **Trial-averaged responses, not simultaneous activity.** Census (`notebooks/16_core_input_census.md`): V1 23P
  targets have a median of 14 recorded proofread inputs (4P: 7), but only ~12-15% of connected pairs share a scan and
  no target has >= 10 same-scan inputs. So a_j = partner j's trial-averaged response to clips shown in every scan.
- **Shared clips** (`notebooks/17_shared_clips.md`): all 13 usable-set scans show the same 96 clips, 6 x 10 repeats
  + 90 x 2 repeats (240 trials/scan, `intervals/Clip`, keyed by `condition_hash`); 144 single-shown clips per scan are
  scan-specific and unused. **Fit on the 90 two-repeat clips, test on the 6 ten-repeat clips**; report performance as a
  fraction of each neuron's noise ceiling (estimated from the 10 repeats).
- **Controls.** (a) degree-preserving shuffled wiring; (b) a **tuning- and distance-matched shuffle** (rewire among
  partners with similar tuning and soma distance), needed because like-to-like wiring means shared tuning alone makes a
  wiring-weighted sum predictive; (c) a data-driven model that sees the same partners' responses without connectome
  weights. The honest wiring contribution is real minus matched shuffle.
- **Scope.** Excitatory, manually co-registered, proofread neurons; V1, 23P targets first (one layer/area).
- **Functional data access:** DANDI 000402 NWB files (one per scan), streamed with `dandi` + `remfile` + `h5py`,
  reading only the needed tables/ROIs. Never download whole NWB files (~70 GB each, mostly raw movie). The DataJoint
  route needs a 225 GB local MySQL container; not used.
- **Responses** (session 18, `scripts/pull_clip_responses.py`, `notebooks/18_clip_responses.md`): 693 neurons (one
  V1 4P partner excluded for a soma-position mismatch) x 96 shared clips x 0.5 s bins, in
  `data/clip_responses_v1822.parquet` (trial means) and `..._trials_...` (per trial). Signals: `deconv` (OASIS AR(1),
  primary), `fsub` (baseline-subtracted fluorescence, sensitivity), and `*_resid` versions (minus each neuron's
  fit-clip mean per bin). The first 2 s of every clip (bins 0-3) are dropped from fit and test.
- **Next step:** session 19, the first model fit (`scripts/fit_wiring_model.py`, `notebooks/19_wiring_model.md`):
  V1 23P targets with >= 3 recorded partners, gain/bias/lag on the wiring-weighted input, with and without an
  unobserved-input term, against degree-preserving, tuning/distance-matched and ridge controls. Results await the
  owner's review before anything here is recorded as a finding.

## Rules

- Pin one materialization version for all analyses (v1822, `config.py`); v1926 only as a labelled side-by-side.
- Always report the shuffled-wiring control next to any real-wiring result.
- Rigor: completeness results must survive a MICrONS-literate reviewer (bootstrap CIs, cell-type matching, match-rule
  sensitivity). Core model is portfolio-grade: honest controls, no overclaiming, no spike-level claims from calcium.
- Never commit data or tokens.
- Scripts import `config` by inserting the repo root into `sys.path` (see existing scripts).

## Layout

- `notebooks/`: analysis scripts and auto-generated result tables, numbered by session (`# %%` cell format for code)
- `scripts/`: pipeline scripts; `data/`: downloaded tables (gitignored); `figures/`: output figures
- Environment: `.venv/` (Python 3.12, Jupyter kernel `microns`), pinned versions in `requirements.txt`. The repo moved
  from `~/code/wiring-worth` to `~/wiring-worth` and the venv was rebuilt on 2026-11-09; run scripts with
  `.venv/bin/python` from the repo root.
