"""Session 20: robustness of the session-19 wiring-model gaps.

(1) Cluster bootstrap. Partner clusters are not usable: targets linked by shared recorded partners form a single
    connected component (all 174 targets), so resampling partner clusters would resample the whole data set.
    Fallback, as specified: resample the targets' scans (the scan that supplies each target's response) with
    replacement, pool their targets, take the median per-target gap. Compared with the session-19 target bootstrap.
(2) Dose-response (deconv, count weights, both model versions): OLS slope of each target's real minus
    signal-correlation-shuffle gap on (a) its number of recorded partners and (b) its summed synapse count from
    recorded partners, each as a separate simple regression; bootstrap CIs over targets and over scans.

Gaps are in fraction-of-ceiling units: (r_real - r_shuffle) / sqrt(Spearman-Brown reliability), targets with a
non-positive reliability dropped, as in session 19.

Run from the repo root after scripts/fit_wiring_model.py:  .venv/bin/python scripts/robustness_20.py
Outputs: notebooks/20_robustness.md, figures/20_dose_response.png/.pdf
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from config import VERSION  # noqa: E402

N_BOOT = 10000
SIGNALS = ["deconv", "deconv_resid"]
WEIGHTINGS = ["count", "size"]
VERSIONS = ["wiring", "wiring + unobserved"]
GAPS = [("matched shuffle", "r_matched"), ("signal-correlation shuffle", "r_sigcorr")]
rng = np.random.default_rng(20)


def target_boot(v, stat=np.median):
    b = np.array([stat(v[i]) for i in rng.integers(0, len(v), (N_BOOT, len(v)))])
    return np.percentile(b, [2.5, 97.5])


def scan_boot(df, fn):
    """Resample scans (clusters) with replacement; fn(pooled frame) -> statistic."""
    groups = [g for _, g in df.groupby("scan")]
    out = []
    for _ in range(N_BOOT):
        pick = rng.integers(0, len(groups), len(groups))
        out.append(fn(pd.concat([groups[i] for i in pick])))
    return np.nanpercentile(out, [2.5, 97.5])


def slope(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    xc = x - x.mean()
    return (xc @ (y - y.mean())) / (xc @ xc) if (xc @ xc) > 0 else np.nan


def main():
    res = pd.read_parquet(ROOT / f"data/wiring_model_v{VERSION}.parquet")
    cr = pd.read_parquet(ROOT / f"data/clip_responses_v{VERSION}.parquet",
                         columns=["root_id", "session", "scan_idx"]).drop_duplicates("root_id")
    res = res.merge(cr, on="root_id")
    res["scan"] = res.session.astype(str) + "-" + res.scan_idx.astype(str)
    res = res[res.ceiling > 0].copy()
    for name, c in GAPS:
        res[f"gap {name}"] = (res.r_real - res[c]) / np.sqrt(res.ceiling)

    # partner-sharing structure among targets (why partner clusters are not used)
    ids = np.sort(cr.root_id.unique())
    syn = pd.read_parquet(ROOT / f"data/synapses_usable_v{VERSION}.parquet")
    syn = syn[(syn.pre_root_id != syn.post_root_id) & syn.pre_root_id.isin(ids) & syn.post_root_id.isin(ids)]
    tg = np.sort(res.root_id.unique())
    e = syn[syn.post_root_id.isin(tg)].groupby(["pre_root_id", "post_root_id"]).size().rename("n").reset_index()
    T = {r: i for i, r in enumerate(tg)}; P = {r: i for i, r in enumerate(e.pre_root_id.unique())}
    B = csr_matrix((np.ones(len(e)), (e.post_root_id.map(T), e.pre_root_id.map(P))), shape=(len(T), len(P)))
    n_comp, _ = connected_components(B @ B.T, directed=False)
    share = B.sum(0).A1
    per_t = e.groupby("post_root_id").agg(n_partners=("pre_root_id", "nunique"), n_syn=("n", "sum"))
    assert (res.n_partners.to_numpy() == res.root_id.map(per_t.n_partners).to_numpy()).all(), "partner counts differ"
    res = res.drop(columns="n_partners").join(per_t, on="root_id")

    fmt = lambda m, ci: f"{m:.3f} [{ci[0]:.3f}, {ci[1]:.3f}]"
    nscan = res.drop_duplicates("root_id").groupby("scan").size()
    L = [f"# Session 20: robustness of the session-19 gaps (v{VERSION}, auto-generated)\n",
         "Numbers only; no interpretation (owner review pending).\n",
         "## 1. Cluster bootstrap\n",
         f"Partner clusters: targets linked by shared recorded partners form {n_comp} connected component(s) "
         f"({len(tg)} targets, {len(P)} partners; {(share > 1).mean():.0%} of partners contact > 1 target, up to "
         f"{int(share.max())}). Resampling partner clusters would resample the whole data set, so the fallback is "
         f"used: resample the targets' scans. {len(nscan)} scans hold targets ("
         + ", ".join(f"{k}: {v}" for k, v in nscan.items()) + " targets). The statistic is the median per-target "
         f"gap over the pooled targets; {N_BOOT} draws. With {len(nscan)} unequal clusters the percentile CI is "
         f"coarse. Scan clustering does not capture partners shared across scans.\n",
         "| signal | weights | gap: real minus | version | median | target bootstrap 95% CI | scan bootstrap 95% CI "
         "| CI width ratio (scan / target) |", "|:--|:--|:--|:--|--:|:--|:--|--:|"]
    for s in SIGNALS:
        for wn in WEIGHTINGS:
            for name, _ in GAPS:
                for v in VERSIONS:
                    d = res[(res.signal == s) & (res.weighting == wn) & (res.version == v)]
                    g = d[f"gap {name}"].to_numpy()
                    ct = target_boot(g); cs = scan_boot(d, lambda x: np.median(x[f"gap {name}"]))
                    L.append(f"| {s} | {wn} | {name} | {v} | {np.median(g):.3f} | [{ct[0]:.3f}, {ct[1]:.3f}] | "
                             f"[{cs[0]:.3f}, {cs[1]:.3f}] | {(cs[1] - cs[0]) / (ct[1] - ct[0]):.2f} |")
        print(f"  cluster bootstrap {s} done")

    L += ["\n## 2. Dose-response (deconv, count weights)\n",
          "Gap = real minus signal-correlation shuffle, fraction of ceiling. Separate simple OLS regressions on the "
          "number of recorded partners and on the summed synapse count from recorded partners. Slope CIs: bootstrap "
          f"over targets and over scans ({N_BOOT} draws each).\n",
          "| version | predictor | n | slope (gap per unit) | target bootstrap 95% CI | scan bootstrap 95% CI |",
          "|:--|:--|--:|--:|:--|:--|"]
    gcol = "gap signal-correlation shuffle"
    dd = {}
    for v in VERSIONS:
        d = res[(res.signal == "deconv") & (res.weighting == "count") & (res.version == v)].copy()
        dd[v] = d
        for pred, lab in [("n_partners", "recorded partners"), ("n_syn", "summed synapse count")]:
            x, y = d[pred].to_numpy(float), d[gcol].to_numpy()
            idx = rng.integers(0, len(d), (N_BOOT, len(d)))
            bt = np.percentile([slope(x[i], y[i]) for i in idx], [2.5, 97.5])
            bs = scan_boot(d, lambda z: slope(z[pred], z[gcol]))
            L.append(f"| {v} | {lab} | {len(d)} | {slope(x, y):.4f} | [{bt[0]:.4f}, {bt[1]:.4f}] | "
                     f"[{bs[0]:.4f}, {bs[1]:.4f}] |")
    d0 = dd["wiring"]
    L += [f"\nRecorded partners per target: median {d0.n_partners.median():.0f}, range {d0.n_partners.min()}-"
          f"{d0.n_partners.max()}; summed synapse count: median {d0.n_syn.median():.0f}, range {d0.n_syn.min()}-"
          f"{d0.n_syn.max()}; Pearson r between the two predictors {np.corrcoef(d0.n_partners, d0.n_syn)[0, 1]:.2f}.\n"]

    # binned medians for the figure and the notebook
    edges = np.unique(np.quantile(d0.n_partners, np.linspace(0, 1, 7)))
    L += ["Binned median gap by recorded-partner count (sextiles):\n",
          "| partners | n | median gap, wiring | median gap, wiring + unobserved |", "|:--|--:|--:|--:|"]
    bins = {}
    for v, d in dd.items():
        d["pbin"] = pd.cut(d.n_partners, edges, include_lowest=True)
        bins[v] = d.groupby("pbin", observed=True).agg(x=("n_partners", "median"), y=(gcol, "median"),
                                                      n=(gcol, "size"))
    for (iv, a), (_, b) in zip(bins["wiring"].iterrows(), bins["wiring + unobserved"].iterrows()):
        L.append(f"| {iv} | {int(a.n)} | {a.y:.3f} | {b.y:.3f} |")
    L.append("\n## Figure\n\n`figures/20_dose_response.png`: per-target gap vs. recorded-partner count, with binned "
             "medians (sextiles of partner count), for both model versions.\n")
    (ROOT / "notebooks/20_robustness.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))

    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.4))
    for ax, v in zip(axes, VERSIONS):
        d = dd[v]
        lo, hi = np.percentile(d[gcol], [1, 99])
        ax.axhline(0, color="0.8", lw=0.6, zorder=0)
        ax.scatter(d.n_partners, d[gcol].clip(lo, hi), s=12, color="#2a78d6", alpha=0.6, edgecolor="#fcfcfb",
                   linewidth=0.5, zorder=1)
        b = bins[v]
        ax.plot(b.x, b.y, color="#0b0b0b", lw=2, marker="o", ms=4, zorder=2)
        ax.annotate("binned median", (b.x.iloc[-1], b.y.iloc[-1]), xytext=(4, 6), textcoords="offset points",
                    color="#0b0b0b")
        n_clip = ((d[gcol] < lo) | (d[gcol] > hi)).sum()
        ax.set_ylim(lo - 0.02, hi + 0.02)
        ax.set_xlabel("recorded presynaptic partners")
        ax.set_ylabel("real minus signal-corr. shuffle\n(fraction of ceiling)")
        ax.set_title(f"deconv, count weights, {v}\n{len(d)} targets, {n_clip} clipped to edge", fontsize=8)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(ROOT / f"figures/20_dose_response.{ext}", dpi=200)


if __name__ == "__main__":
    sys.exit(main())
