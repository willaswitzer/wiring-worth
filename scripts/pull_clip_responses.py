"""Deconvolved responses of the usable neurons to the 96 shared clips (core-model step 2).

Streams only the needed fluorescence columns from the DANDI 000402 NWB files (remfile + h5py); never downloads a file.
Raw traces are cached per scan, so changes to deconvolution or binning rerun locally.

What the NWB files hold (checked on session 4 scan 7, see notebooks/18_clip_responses.md):
  - processing/ophys/Fluorescence/RoiResponseSeries{field}/data: (frames, ROIs) fluorescence, one series per field.
    No deconvolved activity and no dF/F are stored, so we deconvolve here.
  - ROI ids restart at 1 in every field. Our scan-wide unit_id = (ROIs in all lower-numbered fields) + local id, and
    the trace column is local id - 1. Verified against the soma points stored in PlaneSegmentation.
  - All fields of a scan share one timestamp vector (6.3-9.6 Hz), on the same clock as intervals/Clip.

Signals (both kept; deconvolved is primary, fluorescence is the sensitivity signal):
  - fsub:   fluorescence minus a suite2p-style maximin baseline (Gaussian smoothing, 60 s min-then-max filter).
  - deconv: OASIS AR(1) (oasis-deconv package) on fsub, lambda = 0, fixed decay tau = 1.25 s (GCaMP6s).
            Non-negative, arbitrary units: an event-rate proxy, not a spike count.
  - *_resid: the same minus each neuron's across-clip mean response in each time bin. The mean is taken over the
            90 fit clips only, so no test-clip information leaks into the fit; it removes the clip-invariant time
            course (onset transient, drift within a trial) that would otherwise look like stimulus prediction.

Binning: each 10 s clip trial is split into 20 bins of 0.5 s (frames assigned by timestamp). Bins 0-3 (the first 2 s)
are dropped from every output: clips run back to back, so those bins mix in the previous clip's response and the
onset transient. Kept bins keep their original index (4-19).

Exclusion: a neuron whose NWB soma point lies > 5 um from its coregistered nucleus point is dropped if it has a
core-model role (a V1 23P target with usable inputs, or a usable presynaptic partner of one). Others are kept
and listed in the notebook.

Run from the repo root:
    .venv/bin/python scripts/pull_clip_responses.py --scan 4 7   # one scan (test)
    .venv/bin/python scripts/pull_clip_responses.py              # all usable-set scans (resumes per scan)

Outputs: data/clip_responses/raw_ses{S}_scan{N}_v{VERSION}.npz (raw trace cache),
         data/clip_responses_trials_v{VERSION}.parquet (per trial), data/clip_responses_v{VERSION}.parquet
         (trial means), notebooks/18_clip_responses.md (text below the hand-written marker is kept on rerun)
"""
import argparse, re, sys, time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import remfile
from dandi.dandiapi import DandiAPIClient
from oasis.oasis_methods import oasisAR1
from scipy.ndimage import gaussian_filter1d, maximum_filter1d, minimum_filter1d

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from config import VERSION  # noqa: E402

DANDISET = "000402"
TAU = 1.25          # s, GCaMP6s decay (suite2p guidance)
BASE_WIN = 60.0     # s, maximin baseline window
BASE_SIG = 10.0     # frames, Gaussian smoothing before maximin (suite2p default sig_baseline)
CLIP_DUR = 10.0     # s, every Clip trial lasts 10 s (checked)
BIN = 0.5           # s
N_BINS = int(round(CLIP_DUR / BIN))
FIRST_BIN = 4       # drop the first 2 s of every clip (previous-clip carryover, onset transient)
MISMATCH_UM = 5.0   # soma-point mismatch threshold for the exclusion rule
SIGNALS = ["deconv", "fsub"]
CACHE = ROOT / "data" / "clip_responses"
NOTEBOOK = ROOT / "notebooks" / "18_clip_responses.md"
MARKER = "<!-- hand-written notes below are kept on rerun -->"


# ---------------------------------------------------------------- signals
def baseline_subtract(f, fs):
    """suite2p-style maximin baseline: smooth, running min, then running max, over BASE_WIN seconds."""
    win = int(BASE_WIN * fs)
    sm = gaussian_filter1d(f, sigma=BASE_SIG)
    base = maximum_filter1d(minimum_filter1d(sm, win, mode="nearest"), win, mode="nearest")
    return f - base


def deconvolve(fsub, g):
    _, s = oasisAR1(np.ascontiguousarray(fsub, dtype=np.float64), g, lam=0.0, s_min=0.0)
    return np.clip(s, 0, None)


# ---------------------------------------------------------------- NWB access
def scan_assets():
    """{(session, scan_idx): content URL} for every NWB file in the dandiset."""
    out = {}
    with DandiAPIClient() as client:
        for a in client.get_dandiset(DANDISET).get_assets():
            m = re.search(r"ses-(\d+).*?scan-(\d+)", a.path)
            if m and a.path.endswith(".nwb"):
                out[(int(m[1]), int(m[2]))] = a.get_content_url(follow_redirects=1, strip_query=True)
    return out


def decode(x):
    return np.array([v.decode() if isinstance(v, bytes) else str(v) for v in x], dtype=object)


def field_offsets(f):
    """{field: (offset, n_rois)}; unit_id = offset + local id (local ids start at 1)."""
    seg = f["processing/ophys/ImageSegmentation"]
    fields = sorted(int(k.replace("PlaneSegmentation", "")) for k in seg if k.startswith("PlaneSegmentation"))
    out, off = {}, 0
    for k in fields:
        ids = seg[f"PlaneSegmentation{k}/id"][:]
        assert np.array_equal(ids, np.arange(1, len(ids) + 1)), f"field {k}: ROI ids are not 1..n"
        out[k] = (off, len(ids))
        off += len(ids)
    return out


def soma_check(f, units, offs, coreg):
    """Distance (um) between the NWB soma point at the mapped row and the manual-coreg nucleus point."""
    seg = f["processing/ophys/ImageSegmentation"]
    m = units.merge(coreg, on=["session", "scan_idx", "field", "unit_id"], how="left")
    d = []
    for _, r in m.iterrows():
        ps = seg[f"PlaneSegmentation{int(r.field)}"]
        if "pt_x_position" not in ps:
            d.append(np.nan); continue
        i = int(r.unit_id) - offs[int(r.field)][0] - 1
        p = np.array([ps[f"pt_{a}_position"][i] for a in "xyz"]) * np.array([4, 4, 40])  # voxels -> nm
        d.append(np.linalg.norm(p - r[["pt_position_x", "pt_position_y", "pt_position_z"]].to_numpy(float)) / 1e3)
    return np.array(d)


def stream_scan(url, units, coreg, path):
    """Stream one scan's raw traces for `units` (usable rows of this scan) into an npz cache."""
    t0 = time.time()
    with h5py.File(remfile.File(url), "r") as f:
        offs = field_offsets(f)
        units = units.reset_index(drop=True)
        col = np.array([int(u) - offs[int(fl)][0] - 1 for u, fl in zip(units.unit_id, units.field)])
        n_f = units.field.astype(int).map(lambda k: offs[k][1]).to_numpy()
        assert ((col >= 0) & (col < n_f)).all(), "unit_id outside its field's ROI range"
        dist = soma_check(f, units, offs, coreg)

        fl = f["processing/ophys/Fluorescence"]
        ts = fl[f"RoiResponseSeries{int(units.field.iloc[0])}/timestamps"][:]
        traces = np.empty((len(units), len(ts)), dtype=np.float32)
        for k in sorted(units.field.unique()):
            k = int(k)
            assert np.array_equal(fl[f"RoiResponseSeries{k}/timestamps"][:], ts), "fields differ in timestamps"
            rows = np.nonzero(units.field.to_numpy() == k)[0]
            order = rows[np.argsort(col[rows])]
            traces[order] = fl[f"RoiResponseSeries{k}/data"][:, col[order]].T  # h5py needs increasing columns

        clip = f["intervals/Clip"]
        np.savez(path, traces=traces, ts=ts, root_id=units.root_id.to_numpy(np.int64),
                 field=units.field.to_numpy(int), unit_id=units.unit_id.to_numpy(int), soma_dist_um=dist,
                 start_time=clip["start_time"][:], stop_time=clip["stop_time"][:],
                 condition_hash=decode(clip["condition_hash"][:]).astype(str))
    print(f"  streamed {len(units)} units x {len(ts)} frames in {time.time() - t0:.0f} s")


def process_scan(path, session, scan_idx, shared):
    """Per-trial binned responses (all 20 bins) for one cached scan."""
    z = np.load(path)
    ts = z["ts"]
    trials = pd.DataFrame({"start_time": z["start_time"], "stop_time": z["stop_time"],
                           "condition_hash": z["condition_hash"]})
    trials = trials[trials.condition_hash.isin(shared)].sort_values("start_time").reset_index(drop=True)
    trials["repeat"] = trials.groupby("condition_hash").cumcount()
    assert np.allclose(trials.stop_time - trials.start_time, CLIP_DUR, atol=0.05)

    fs = 1.0 / np.median(np.diff(ts))
    g = np.exp(-1.0 / (TAU * fs))
    tr_idx = np.searchsorted(trials.start_time.to_numpy(), ts, side="right") - 1
    rel = ts - trials.start_time.to_numpy()[np.clip(tr_idx, 0, None)]
    ok = (tr_idx >= 0) & (rel >= 0) & (rel < CLIP_DUR)
    fr = np.nonzero(ok)[0]
    key = tr_idx[ok] * N_BINS + np.minimum((rel[ok] / BIN).astype(int), N_BINS - 1)
    counts = np.bincount(key, minlength=len(trials) * N_BINS)
    assert counts.min() >= 1, "a (trial, bin) received no frames"

    def binned(x):
        return (np.bincount(key, weights=x[fr], minlength=len(trials) * N_BINS) / counts).astype(np.float32)

    rows = []
    for i in range(len(z["root_id"])):
        fsub = baseline_subtract(z["traces"][i].astype(np.float64), fs)
        rows.append(pd.DataFrame({
            "root_id": z["root_id"][i], "session": session, "scan_idx": scan_idx, "field": z["field"][i],
            "unit_id": z["unit_id"][i], "soma_dist_um": z["soma_dist_um"][i],
            "condition_hash": np.repeat(trials.condition_hash.to_numpy(), N_BINS),
            "repeat": np.repeat(trials.repeat.to_numpy(), N_BINS),
            "bin": np.tile(np.arange(N_BINS), len(trials)),
            "deconv": binned(deconvolve(fsub, g)), "fsub": binned(fsub)}))
    print(f"  session {session} scan {scan_idx}: {len(rows)} units, {len(trials)} trials, fs={fs:.3f} Hz, "
          f"frames/bin {counts.min()}-{counts.max()}")
    return pd.concat(rows, ignore_index=True)


# ---------------------------------------------------------------- checks
def split_half(tr, col, shuffle=False):
    """Spearman-Brown split-half reliability per neuron on the 10-repeat clips (6 clips x kept bins):
    correlation of the odd-repeat mean with the even-repeat mean, over all (clip, bin) points.
    shuffle: control, the even-repeat mean of a *different* clip is used (every cyclic clip shift, averaged), so
    only the clip-invariant time course can make it positive."""
    out = {}
    for uid, g in tr[tr.n_repeats == 10].groupby("root_id"):
        a = g.pivot_table(index=["condition_hash", "bin"], columns="repeat", values=col)
        x = a.to_numpy().reshape(a.index.levshape[0], a.index.levshape[1], a.shape[1])  # (clip, bin, repeat)
        odd, even = x[:, :, 1::2].mean(2), x[:, :, 0::2].mean(2)
        shifts = range(1, len(x)) if shuffle else [0]
        rho = np.mean([np.corrcoef(odd.ravel(), np.roll(even, k, axis=0).ravel())[0, 1] for k in shifts])
        out[uid] = 2 * rho / (1 + rho)
    return pd.Series(out)


def core_roles(u):
    """root_id -> 'target' / 'partner' for the V1 23P core model (definitions as in core_input_census.py)."""
    area = pd.read_parquet(ROOT / f"data/l2l_neurons_v{VERSION}.parquet")[["root_id", "area"]]
    p = pd.read_parquet(ROOT / f"data/pairs_usable_v{VERSION}.parquet")
    p = p[p.Nsyn > 0].merge(area.rename(columns={"root_id": "post_root_id", "area": "post_area"}), on="post_root_id")
    t = p[(p.post_area == "V1") & (p.post_cell_type == "23P")]
    roles = {r: "partner" for r in t.pre_root_id.unique()}
    roles.update({r: "target" for r in t.post_root_id.unique()})  # a neuron that is both counts as target
    return roles, t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan", nargs=2, type=int, metavar=("SESSION", "SCAN"), help="pull one scan only (test)")
    args = ap.parse_args()

    u = pd.read_parquet(ROOT / f"data/usable_set_v{VERSION}_s2.parquet")
    for c in ("session", "scan_idx", "field", "unit_id"):
        u[c] = u[c].astype(int)
    coreg = pd.read_parquet(ROOT / f"data/coregistration_manual_v4_v{VERSION}.parquet")[
        ["session", "scan_idx", "field", "unit_id", "pt_position_x", "pt_position_y", "pt_position_z"]]
    for c in ("session", "scan_idx", "field", "unit_id"):
        coreg[c] = coreg[c].astype(int)

    cl = pd.read_parquet(ROOT / f"data/clips_by_scan_v{VERSION}.parquet")
    cl = cl[cl.column == "condition_hash"]
    n_scans = cl.groupby(["session", "scan_idx"]).ngroups
    per = cl.groupby("value").agg(scans=("scan_idx", "size"), n_repeats=("n_trials", "min"))
    shared = per[(per.scans == n_scans) & (per.n_repeats > 1)]
    assert len(shared) == 96 and set(shared.n_repeats) == {2, 10}, "shared-clip set changed; recheck step 17"

    scans = sorted(set(zip(u.session, u.scan_idx)))
    if args.scan:
        scans = [tuple(args.scan)]
    CACHE.mkdir(exist_ok=True)
    assets = None
    parts = []
    for s in scans:
        path = CACHE / f"raw_ses{s[0]}_scan{s[1]}_v{VERSION}.npz"
        if not path.exists():
            assets = assets or scan_assets()
            print(f"session {s[0]} scan {s[1]}: streaming")
            stream_scan(assets[s], u[(u.session == s[0]) & (u.scan_idx == s[1])], coreg, path)
        parts.append(process_scan(path, s[0], s[1], set(shared.index)))
    tr = pd.concat(parts, ignore_index=True)
    tr["n_repeats"] = tr.condition_hash.map(shared.n_repeats).astype(int)
    cnt = tr.groupby(["root_id", "condition_hash", "bin"]).repeat.agg(["size", "nunique"]).reset_index()
    exp = cnt.condition_hash.map(shared.n_repeats)
    assert (cnt["size"].eq(exp) & cnt["nunique"].eq(exp)).all(), "missing or duplicated repeats"
    assert cnt.groupby("root_id").size().eq(96 * N_BINS).all(), "a neuron lacks some shared clips"

    # ---- drop onset bins; subtract the across-clip mean per bin (fit clips only)
    tr = tr[tr.bin >= FIRST_BIN].reset_index(drop=True)
    keys = ["root_id", "session", "scan_idx", "field", "unit_id", "condition_hash", "n_repeats", "bin"]
    mean = tr.groupby(keys, observed=True)[SIGNALS].mean().reset_index()
    bin_mean = mean[mean.n_repeats == 2].groupby(["root_id", "bin"])[SIGNALS].mean()
    for df in (tr, mean):
        bm = bin_mean.reindex(pd.MultiIndex.from_frame(df[["root_id", "bin"]])).to_numpy()
        for j, c in enumerate(SIGNALS):
            df[f"{c}_resid"] = (df[c].to_numpy() - bm[:, j]).astype(np.float32)

    # ---- exclusion: soma-point mismatch with a core-model role
    roles, t = core_roles(u)
    nrn = tr.drop_duplicates("root_id")[["root_id", "session", "scan_idx", "field", "unit_id", "soma_dist_um"]]
    nrn = nrn.merge(u[["root_id", "cell_type", "cc_max"]], on="root_id", how="left")
    nrn = nrn.merge(pd.read_parquet(ROOT / f"data/l2l_neurons_v{VERSION}.parquet")[["root_id", "area"]],
                    on="root_id", how="left")
    nrn["role"] = nrn.root_id.map(roles).fillna("none")
    nrn["n_v1_23p_targets"] = nrn.root_id.map(t.groupby("pre_root_id").post_root_id.nunique()).fillna(0).astype(int)
    mis = nrn[nrn.soma_dist_um > MISMATCH_UM].copy()
    mis["excluded"] = mis.role != "none"
    excl = set(mis.root_id[mis.excluded])
    tr, mean, nrn = (d[~d.root_id.isin(excl)].reset_index(drop=True) for d in (tr, mean, nrn))

    # ---- stimulus locking on the kept bins, with clip-shuffled controls
    rel = pd.DataFrame({
        "deconvolved": split_half(tr, "deconv"),
        "deconvolved, clip-shuffled": split_half(tr, "deconv", shuffle=True),
        "deconvolved, de-meaned": split_half(tr, "deconv_resid"),
        "deconvolved, de-meaned, clip-shuffled": split_half(tr, "deconv_resid", shuffle=True),
        "fluorescence": split_half(tr, "fsub"),
        "fluorescence, de-meaned": split_half(tr, "fsub_resid"),
    })
    nrn = nrn.merge(rel, left_on="root_id", right_index=True)

    suffix = f"_ses{scans[0][0]}_scan{scans[0][1]}" if args.scan else ""
    if not args.scan:
        tr.to_parquet(ROOT / f"data/clip_responses_trials_v{VERSION}.parquet")
        mean.to_parquet(ROOT / f"data/clip_responses_v{VERSION}.parquet")
        print(f"wrote {len(mean)} trial-averaged rows ({mean.root_id.nunique()} neurons)")

    d = nrn.soma_dist_um.dropna()
    q = lambda x: f"{np.nanmedian(x):.2f} [{np.nanpercentile(x, 25):.2f}, {np.nanpercentile(x, 75):.2f}]"
    n_core = nrn.role.ne("none").sum()
    lines = [
        f"# Session 18: clip responses from the NWB files (v{VERSION}, auto-generated"
        f"{', TEST ' + suffix[1:] if args.scan else ''})\n",
        f"Neurons: {len(nrn)} in {len(scans)} scan(s) ({n_core} with a V1 23P core-model role). Shared clips: 96 "
        f"(6 x 10 repeats = test, 90 x 2 = fit). Bins of {BIN} s; **bins 0-{FIRST_BIN - 1} (the first "
        f"{FIRST_BIN * BIN:.0f} s of every clip) are dropped from fit and test**: clips run back to back, so those bins "
        f"mix the previous clip's response with the onset transient. Kept: bins {FIRST_BIN}-{N_BINS - 1} "
        f"({N_BINS - FIRST_BIN} per clip).\n",
        f"Signals: `deconv` = OASIS AR(1) (oasis-deconv package, lambda = 0, tau = {TAU} s) on `fsub` = fluorescence "
        f"minus a maximin baseline ({BASE_WIN:.0f} s). Deconvolved is primary, fluorescence the sensitivity signal. "
        f"`*_resid` = minus the neuron's mean over the 90 fit clips in each bin (removes the clip-invariant time "
        f"course); models are scored on both versions.\n",
        "## unit_id -> trace row\n",
        f"Soma point stored in the NWB at the mapped row vs. manual-coreg nucleus point: {len(d)} neurons with a stored "
        f"point, median {d.median():.2f} um, {(d <= MISMATCH_UM).sum()} within {MISMATCH_UM:.0f} um. "
        f"{nrn.soma_dist_um.isna().sum()} neurons have no stored point.\n",
        f"Mismatches > {MISMATCH_UM:.0f} um (excluded if they have a core-model role):\n",
        mis[["root_id", "session", "scan_idx", "unit_id", "soma_dist_um", "cell_type", "area", "role",
             "n_v1_23p_targets", "excluded"]].round(1).to_markdown(index=False) if len(mis) else "none",
        "\n## Stimulus locking (10-repeat clips, Spearman-Brown split-half reliability, kept bins)\n",
        "| signal | median [IQR] | fraction > 0.3 |", "|:--|:--|--:|",
        *[f"| {c} | {q(nrn[c])} | {(nrn[c] > 0.3).mean():.2f} |" for c in rel.columns],
        f"\nSpearman correlation of deconvolved reliability with the digital-twin cc_max: "
        f"{nrn[['deconvolved', 'cc_max']].corr('spearman').iloc[0, 1]:.2f} (n = {nrn.cc_max.notna().sum()}).\n",
    ]
    out = NOTEBOOK.with_name(NOTEBOOK.stem + suffix + ".md")
    kept = out.read_text().split(MARKER, 1)[1] if out.exists() and MARKER in out.read_text() else "\n"
    out.write_text("\n".join(lines) + "\n" + MARKER + kept)
    print("\n".join(lines))


if __name__ == "__main__":
    sys.exit(main())
