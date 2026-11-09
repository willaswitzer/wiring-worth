"""Paper Fig. 4: wiring vs. controls (deconv, count weights; 173 V1 23P targets with a positive noise ceiling).

A  median fraction of the noise ceiling, scan-bootstrap 95% CIs: real wiring, degree shuffle, tuning/distance-matched
   shuffle, signal-correlation-matched shuffle, ridge; wiring-only and + unobserved input side by side, with the
   unobserved-input-only score as a reference line
B  per-target real vs. signal-correlation-matched shuffle (wiring only), identity line
C  paired gap, real minus each shuffle, median with scan-bootstrap 95% CI, both versions

Score = test r / sqrt(Spearman-Brown reliability). Shuffle scores are each target's mean over 200 shuffles.
Inputs: data/wiring_model_v1822.parquet, data/clip_responses_v1822.parquet (target scans).
Outputs: figures/fig4_wiring_model.png/.pdf, notebooks/fig4_wiring_model_table.md
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from config import VERSION  # noqa: E402
import paper_style as S  # noqa: E402

V = f"v{VERSION}"
MODELS = [("real", "r_real", "real\nwiring"), ("degree", "r_degree", "degree\nshuffle"),
          ("matched", "r_matched", "tuning/\ndistance\nshuffle"), ("sigcorr", "r_sigcorr", "signal-\ncorr.\nshuffle"),
          ("ridge", "r_ridge", "ridge\n(free\nweights)")]
SHUF = MODELS[1:4]
VERS = [("wiring", "wiring only"), ("wiring + unobserved", "+ unobserved input")]


def load():
    res = pd.read_parquet(ROOT / f"data/wiring_model_{V}.parquet")
    res = res[(res.signal == "deconv") & (res.weighting == "count") & (res.ceiling > 0)].copy()
    sc = pd.read_parquet(ROOT / f"data/clip_responses_{V}.parquet", columns=["root_id", "session", "scan_idx"]) \
        .drop_duplicates("root_id")
    res = res.merge(sc, on="root_id")
    res["scan"] = res.session.astype(str) + "-" + res.scan_idx.astype(str)
    for _, c, _ in MODELS + [("u", "r_u_only", "")]:
        res["f_" + c] = res[c] / np.sqrt(res.ceiling)
    return res


def main():
    S.setup()
    res = load()
    d = {v: res[res.version == v] for v, _ in VERS}
    stat = {}
    for v, _ in VERS:
        for k, c, _ in MODELS + [("u", "r_u_only", "")]:
            x = d[v]["f_" + c]
            if x.notna().all():
                stat[(v, k)] = (np.median(x), *S.scan_boot(x, d[v].scan))
        for k, c, _ in SHUF:
            g = d[v]["f_r_real"] - d[v]["f_" + c]
            stat[(v, "gap " + k)] = (np.median(g), *S.scan_boot(g, d[v].scan))

    fig = S.plt.figure(figsize=(S.WIDTH, 5.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.15])
    axA, axB, axC = fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    # A
    ax = axA
    ticks, labels = [], []
    for gi, (v, vlab) in enumerate(VERS):
        x0 = gi * (len(MODELS) + 1)
        for i, (k, _, lab) in enumerate(MODELS):
            m, lo, hi = stat[(v, k)]
            ax.errorbar(x0 + i, m, yerr=[[m - lo], [hi - m]], fmt="o", color=S.C[k], **S.ERR)
            ticks.append(x0 + i); labels.append(lab)
        ax.text(x0 + (len(MODELS) - 1) / 2, 0.98, vlab, transform=ax.get_xaxis_transform(), ha="center",
                va="top", fontsize=7.5)
    m_u = stat[("wiring + unobserved", "u")][0]
    xr = len(MODELS) + 1
    ax.hlines(m_u, xr - 0.4, xr + len(MODELS) - 0.6, color=S.C["unobserved"], lw=0.8, ls=(0, (3, 2)), zorder=0)
    ax.text(xr + len(MODELS) - 0.5, m_u, "unobserved\ninput only", fontsize=6.5, color=S.C["unobserved"],
            va="center", ha="left")
    ax.set_xticks(ticks); ax.set_xticklabels(labels, fontsize=6.5)
    ax.set_xlim(-0.6, xr + len(MODELS) + 0.9)
    ax.set_ylim(0, 0.5)
    ax.set_ylabel("median score\n(fraction of noise ceiling)")
    S.panel(ax, "A", "Prediction of test clips (deconvolved responses, synapse-count weights)")

    # B
    ax = axB
    dw = d["wiring"]
    x, y = dw.f_r_sigcorr, dw.f_r_real
    lim = (-0.5, 1.0)
    n_clip = int(((x < lim[0]) | (x > lim[1]) | (y < lim[0]) | (y > lim[1])).sum())
    ax.plot(lim, lim, color="0.55", lw=0.8, zorder=0)
    ax.axhline(0, color="0.85", lw=0.6, zorder=0); ax.axvline(0, color="0.85", lw=0.6, zorder=0)
    ax.scatter(x.clip(*lim), y.clip(*lim), s=7, color="k", alpha=0.5, lw=0)
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect("equal")
    ax.set_xticks(np.arange(-0.5, 1.01, 0.5)); ax.set_yticks(np.arange(-0.5, 1.01, 0.5))
    ax.set_xlabel("signal-corr. shuffle (fraction of noise ceiling)")
    ax.set_ylabel("real wiring (fraction of noise ceiling)")
    ax.text(0.03, 0.97, f"n = {len(dw)} targets" + (f"\n{n_clip} clipped to edge" if n_clip else ""),
            transform=ax.transAxes, va="top", fontsize=6.5)
    S.panel(ax, "B", "Per target, wiring only")

    # C
    ax = axC
    for i, (k, _, lab) in enumerate(SHUF):
        for (v, _), off, mfc in zip(VERS, (-0.15, 0.15), (None, "white")):
            m, lo, hi = stat[(v, "gap " + k)]
            ax.errorbar(i + off, m, yerr=[[m - lo], [hi - m]], fmt="o", color=S.C[k],
                        mfc=mfc or S.C[k], **S.ERR)
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xticks(range(len(SHUF))); ax.set_xticklabels([lab.replace("/\n", "/").replace("-\n", "-") for _, _, lab in SHUF], fontsize=6.5)
    ax.set_xlim(-0.5, len(SHUF) - 0.5)
    ax.set_ylabel("real − shuffle (fraction of noise ceiling)")
    ax.legend([Line2D([], [], marker="o", ls="", color="k", ms=3.5),
               Line2D([], [], marker="o", ls="", color="k", mfc="white", ms=3.5)],
              [lab for _, lab in VERS], loc="upper right")
    S.panel(ax, "C", "Gain over shuffled wiring")

    S.save(fig, "fig4_wiring_model")
    f = lambda t: f"{t[0]:.3f} [{t[1]:.3f}, {t[2]:.3f}]"
    L = [f"# Fig. 4 values ({V}, auto-generated by scripts/figure_wiring_model.py)\n",
         f"deconv, count weights, n = {len(dw)} targets; medians with scan-bootstrap 95% CIs "
         f"({dw.scan.nunique()} scans, 10000 draws). Fraction of noise ceiling = r / sqrt(Spearman-Brown).\n",
         "| | " + " | ".join(lab for _, lab in VERS) + " |", "|:--|:--|:--|"]
    L += [f"| {lab.replace(chr(10), ' ')} | " + " | ".join(f(stat[(v, k)]) for v, _ in VERS) + " |"
          for k, _, lab in MODELS]
    L += [f"| unobserved input only | | {f(stat[('wiring + unobserved', 'u')])} |"]
    L += [f"| real − {lab.replace(chr(10), ' ')} | " + " | ".join(f(stat[(v, 'gap ' + k)]) for v, _ in VERS) + " |"
          for k, _, lab in SHUF]
    L += [f"\nPanel B: {n_clip} of {len(dw)} targets outside [-0.5, 1.0] are drawn at the edge."]
    (ROOT / "notebooks/fig4_wiring_model_table.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    sys.exit(main())
