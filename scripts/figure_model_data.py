"""Paper Fig. 3: the data behind the core model.

A  recorded presynaptic partners per V1 23P target (693-neuron response set), with the same-scan subset
B  shared-clip design for one scan (session 4, scan 7): test, fit and unused clip trials over the session
C  split-half reliability of the deconvolved responses (10-repeat clips), real vs. clip-shuffled control
D  reliability vs. the digital twin's cc_max, with Spearman rho

Inputs: data/clip_responses*_v1822.parquet, data/clip_responses/raw_ses4_scan7_v1822.npz, data/clips_by_scan_v1822,
        pairs/usable/coregistration/l2l tables. Run from the repo root after scripts/pull_clip_responses.py.
Outputs: figures/fig3_model_data.png/.pdf, notebooks/fig3_model_data_table.md
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from config import VERSION  # noqa: E402
import paper_style as S  # noqa: E402
from pull_clip_responses import split_half  # noqa: E402

V = f"v{VERSION}"
MIN_PARTNERS = 3


def partner_counts():
    """Per V1 23P target in the response set: recorded partners, and those sharing a scan (session 16 rule)."""
    ids = set(pd.read_parquet(ROOT / f"data/clip_responses_{V}.parquet", columns=["root_id"]).root_id)
    area = pd.read_parquet(ROOT / f"data/l2l_neurons_{V}.parquet").set_index("root_id").area
    c = pd.read_parquet(ROOT / f"data/coregistration_manual_v4_{V}.parquet")
    c = c[c.score >= 0]
    scans = c.groupby("pt_root_id")[["session", "scan_idx"]].apply(lambda d: set(zip(d.session, d.scan_idx)))
    p = pd.read_parquet(ROOT / f"data/pairs_usable_{V}.parquet")
    p = p[(p.Nsyn > 0) & p.pre_root_id.isin(ids) & p.post_root_id.isin(ids) & (p.pre_root_id != p.post_root_id)]
    p = p[(p.post_cell_type == "23P") & p.post_root_id.map(area).eq("V1")].copy()
    p["same"] = [bool(scans.get(a, set()) & scans.get(b, set())) for a, b in zip(p.pre_root_id, p.post_root_id)]
    g = p.groupby("post_root_id").agg(n_all=("pre_root_id", "nunique"), n_same=("same", "sum"))
    # every V1 23P neuron in the response set, including those with no recorded partner
    l2l = pd.read_parquet(ROOT / f"data/l2l_neurons_{V}.parquet")
    v1_23p = l2l.root_id[(l2l.area == "V1") & (l2l.cell_type == "23P") & l2l.root_id.isin(ids)]
    return g.reindex(v1_23p.to_numpy(), fill_value=0)


def clip_design():
    z = np.load(ROOT / "data/clip_responses/raw_ses4_scan7_v1822.npz")
    t = pd.DataFrame({"start": z["start_time"], "clip": z["condition_hash"]}).sort_values("start")
    t["n_rep"] = t["clip"].map(t["clip"].value_counts())
    return t


def main():
    S.setup()
    g = partner_counts()
    design = clip_design()
    tr = pd.read_parquet(ROOT / f"data/clip_responses_trials_{V}.parquet")
    rel = pd.DataFrame({"real": split_half(tr, "deconv"), "shuffled": split_half(tr, "deconv", shuffle=True)})
    rel = rel.join(pd.read_parquet(ROOT / f"data/usable_set_{V}_s2.parquet").set_index("root_id").cc_max)
    rho = spearmanr(rel.real, rel.cc_max, nan_policy="omit").statistic

    fig = S.plt.figure(figsize=(S.WIDTH, 5.0), constrained_layout=True)
    gs = fig.add_gridspec(2, 2)
    axA, axB, axC, axD = (fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2))

    # A: fraction of targets with at least k recorded partners
    ax = axA
    k = np.arange(0, 46)
    n_t = len(g)
    for col, c, lab in (("n_all", "k", "any scan"), ("n_same", "tab:blue", "same scan as the target")):
        frac = np.array([(g[col] >= kk).mean() for kk in k])
        ax.step(k, frac, where="post", color=c, lw=1.1, label=lab)
    ax.axvline(MIN_PARTNERS, color="0.55", lw=0.8, ls=(0, (1, 2)), zorder=0)
    n_model = int((g.n_all >= MIN_PARTNERS).sum()); n_same3 = int((g.n_same >= MIN_PARTNERS).sum())
    for n, c, off, va in ((n_model, "k", (6, 3), "bottom"), (n_same3, "tab:blue", (6, -4), "top")):
        ax.plot(MIN_PARTNERS, n / n_t, "o", color=c, ms=3.5, zorder=3)
        ax.annotate(f"{n} targets", (MIN_PARTNERS, n / n_t), xytext=off, textcoords="offset points",
                    color=c, fontsize=6.5, va=va)
    ax.set_xlim(0, 45); ax.set_ylim(0, 1.1)
    ax.set_xlabel("recorded presynaptic partners, k (neurons)")
    ax.set_ylabel(f"fraction of V1 23P targets with ≥ k\n(of {n_t})")
    ax.legend(loc="upper right")
    S.panel(ax, "A", "Recorded inputs per target")

    # B: clip design
    ax = axB
    rows = [(10, "test: 6 clips × 10 repeats", "k"), (2, "fit: 90 clips × 2 repeats", "tab:blue"),
            (1, "unused: 144 clips × 1", "0.65")]
    for y, (n, lab, col) in enumerate(rows):
        d = design[design.n_rep == n]
        ax.vlines(d.start / 60, y - 0.35, y + 0.35, color=col, lw=0.6)
        ax.text(design.start.max() / 60 * 1.01, y, f" {len(d)} trials", va="center", fontsize=6.5, color="0.35")
    ax.set_yticks(range(3)); ax.set_yticklabels([r[1] for r in rows])
    ax.set_xlabel("time in session (min)")
    ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    S.panel(ax, "B", "Clip trials in one scan (session 4, scan 7)")
    ax.set_ylim(2.5, -1.2)
    ax.text(0, -0.8, "test clips play in 10 blocks of 6;\nadjacent trials merge at this scale", transform=ax.get_yaxis_transform(), fontsize=6.5, color="0.35",
            va="center")

    # C: reliability vs. control
    ax = axC
    b = np.linspace(-0.45, 1.0, 30)
    ax.hist(rel.shuffled, bins=b, color="0.55", alpha=0.55, lw=0, label="clip-shuffled control\n(median " + f"{rel.shuffled.median():.2f}".replace("-", "−") + ")")
    ax.hist(rel.real, bins=b, color="k", histtype="step", lw=1.1, label=f"real\n(median {rel.real.median():.2f})")
    ax.axvline(0, color="k", lw=0.6)
    ax.set_xlabel("split-half reliability, Spearman-Brown corrected (r)")
    ax.set_ylabel("neurons (count)")
    ax.set_xlim(-0.45, 1.02)
    ax.legend(loc="upper right")
    S.panel(ax, "C", f"Repeatability of responses (n = {len(rel)})")

    # D: reliability vs. cc_max
    ax = axD
    ax.scatter(rel.cc_max, rel.real, s=6, color="k", alpha=0.45, lw=0)
    ax.set_xlabel("digital-twin cc_max (r)")
    ax.set_ylabel("split-half reliability (r)")
    ax.text(0.03, 0.97, f"Spearman ρ = {rho:.2f}, n = {rel.cc_max.notna().sum()}", transform=ax.transAxes,
            va="top", fontsize=6.5)
    S.panel(ax, "D", "Agreement with the digital twin")

    S.save(fig, "fig3_model_data")
    L = [f"# Fig. 3 values ({V}, auto-generated by scripts/figure_model_data.py)\n",
         f"- A: {len(g)} V1 23P neurons in the response set; {(g.n_all >= 1).sum()} with >= 1 recorded partner; "
         f"{n_model} with >= {MIN_PARTNERS} (model targets). "
         f"Recorded partners per target: median {g.n_all.median():.0f}, range {g.n_all.min()}-{g.n_all.max()}. "
         f"Same-scan partners: median {g.n_same.median():.0f}, max {g.n_same.max()}; "
         f"{(g.n_same >= MIN_PARTNERS).sum()} targets with >= {MIN_PARTNERS}.",
         f"- B: session 4 scan 7, {len(design)} clip trials: "
         + ", ".join(f"{(design.n_rep == n).sum()} trials of {design[design.n_rep == n]['clip'].nunique()} clips x {n}"
                     for n in (10, 2, 1)) + ".",
         f"- C: split-half reliability (deconv, 10-repeat clips, kept bins): median {rel.real.median():.3f} "
         f"(IQR {rel.real.quantile(.25):.3f}-{rel.real.quantile(.75):.3f}); clip-shuffled control median "
         f"{rel.shuffled.median():.3f}. n = {len(rel)} neurons.",
         f"- D: Spearman rho with cc_max {rho:.3f} (n = {rel.cc_max.notna().sum()})."]
    (ROOT / "notebooks/fig3_model_data_table.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    sys.exit(main())
