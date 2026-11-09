"""Shared style for paper figures, matching figures/08_history (scripts/figure_history.py).

Inter 8 pt, no top/right spines, 7.2 in wide, panel titles "A  Title" on the left, matplotlib tab: palette, black
zero lines, small error-bar markers, frameless legends, 300 dpi PNG + PDF.
Inter must be installed (https://github.com/rsms/inter, OFL); a warning is printed if it is missing.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager

ROOT = Path(__file__).resolve().parents[1]
WIDTH = 7.2  # in

# one colour per model, used in every core-model figure
C = {"real": "k", "degree": "0.55", "matched": "tab:purple", "sigcorr": "tab:green", "ridge": "tab:blue",
     "unobserved": "0.35"}
ERR = dict(ms=3.5, capsize=1.5, lw=0.9)  # error-bar style from figure 08


def setup():
    if not any(f.name == "Inter" for f in font_manager.fontManager.ttflist):
        print("warning: Inter not installed; falling back to the default sans-serif")
    plt.rcParams.update({"font.size": 8, "font.family": "sans-serif",
                         "font.sans-serif": ["Inter", "DejaVu Sans"],
                         "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42, "legend.frameon": False, "legend.fontsize": 6.5})


def panel(ax, letter, title):
    ax.set_title(f"{letter}  {title}", loc="left")


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(ROOT / "figures" / f"{name}.{ext}", dpi=300)


def scan_boot(values, scans, stat=np.median, n_boot=10000, seed=0):
    """Percentile 95% CI of stat over pooled values, resampling scans (clusters) with replacement."""
    rng = np.random.default_rng(seed)
    values = np.asarray(values, float); scans = np.asarray(scans)
    groups = [values[scans == s] for s in np.unique(scans)]
    draws = rng.integers(0, len(groups), (n_boot, len(groups)))
    b = np.array([stat(np.concatenate([groups[i] for i in d])) for d in draws])
    return np.percentile(b, [2.5, 97.5])
