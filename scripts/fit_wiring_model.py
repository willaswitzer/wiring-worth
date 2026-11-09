"""Session 19: first wiring-model fit for V1 23P targets, against shuffled-wiring and data-driven controls.

Model, per target:  r(t) = g * x(t - lag) + b        (version "wiring")
                    r(t) = g * x(t - lag) + h * u(t - lag) + b   (version "wiring + unobserved")
  x(t) = sum_j w_j a_j(t) over the target's recorded presynaptic partners j; a_j z-scored per neuron on the 90 fit clips.
  w_j  = (a) synapse count or (b) summed synapse size (synapses_pni_2 `size`).
  u(t) = mean z-scored response of all V1 usable neurons except the target and the model's partners.
  lag in {0, 1, 2} bins (0.5 s), chosen by 5-fold cross-validation over fit clips (folds = whole clips); g, h, b by
  least squares on all fit clips. Every lag, model and control is scored on bins 6-19 (kept bins 4-19 minus the
  2 needed for the largest lag), so all lags read inputs from kept bins only.

Controls (same targets, same model, same lag rule):
  degree:  each real partner replaced by a random V1 usable presynaptic neuron of the same cell type (weight kept),
           200 shuffles per target, no repeats within a shuffle where the pool allows.
  matched: as degree, but the replacement also shares the real partner's bin of preferred orientation, RF location
           (readout_loc x and y) and soma distance to the target. Bin counts are chosen as the finest grid that
           leaves >= 5 candidates for >= 90% of real partner edges; edges below 5 coarsen (distance, then RF, then
           orientation) until they reach 5. 200 shuffles.
  matched, fine bins (sensitivity): 6 orientation bins (30 deg) x 3 x 3 RF x 3 distance, falling back to the main
           grid and then down the same ladder where < 5 candidates. 200 shuffles.
  signal-correlation: replacement has the same cell type and a fit-clip signal correlation with the target within
           +-0.05 of the real partner's (window widened in 0.025 steps until >= 5 candidates). Computed per signal
           on the 90 fit clips, all kept bins, lag 0. 200 shuffles.
  The two later shuffles use their own random generator, so the degree/matched draws and CV folds match run 1.
  ridge:   free weights on the same partners' responses (+ u in the second version), lag and penalty chosen jointly by
           the same cross-validation.
  u only:  the unobserved-input term alone (reference for the second version).

Score: Pearson r on the 6 test clips (trial means over 10 repeats), divided by the target's noise ceiling =
sqrt(Spearman-Brown-corrected split-half r) on the same clips and bins (the r a noise-free model could reach against
a 10-repeat mean). The `ceiling` column stores the Spearman-Brown reliability itself. Signals: deconv, deconv_resid (primary), fsub, fsub_resid
(sensitivity). Targets with a non-positive ceiling are dropped from fraction-of-ceiling statistics.

Run from the repo root:  .venv/bin/python scripts/fit_wiring_model.py
Outputs: data/wiring_model_v{VERSION}.parquet (per target), notebooks/19_wiring_model.md, figures/19_wiring_model.png/.pdf
"""
import sys, time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from config import VERSION  # noqa: E402

SIGNALS = ["deconv", "deconv_resid", "fsub", "fsub_resid"]
WEIGHTINGS = ["count", "size"]
LAGS = (0, 1, 2)
FIRST_KEPT, N_BINS = 4, 20
KB = N_BINS - FIRST_KEPT                       # 16 kept bins per clip
RB = np.arange(max(LAGS), KB)                  # scored bins (kept index 2..15 = bins 6..19)
MIN_PARTNERS, N_SHUF, N_FOLDS, N_BOOT = 3, 200, 5, 10000
MIN_CAND, CAND_FRAC = 5, 0.90
GRID = dict(n_ori=(2, 3, 4, 6, 8), n_rf=(2, 3), n_dist=(2, 3, 4))  # >= 2 bins: every dimension matched
FINE = (6, 3, 3)                               # finer-bin sensitivity grid (n_ori, n_rf, n_dist)
SC_WIN, SC_STEP = 0.05, 0.025                  # signal-correlation window and widening step
ALPHAS = np.logspace(-2, 5, 15)
rng = np.random.default_rng(19)
rng2 = np.random.default_rng(1919)             # draws for the shuffles added in run 2


# ---------------------------------------------------------------- data
def load():
    mean = pd.read_parquet(ROOT / f"data/clip_responses_v{VERSION}.parquet")
    trials = pd.read_parquet(ROOT / f"data/clip_responses_trials_v{VERSION}.parquet")
    ids = np.sort(mean.root_id.unique())
    clips = mean.drop_duplicates("condition_hash").set_index("condition_hash").n_repeats
    fit = np.sort(clips.index[clips == 2].to_numpy()); test = np.sort(clips.index[clips == 10].to_numpy())
    order = np.concatenate([fit, test])
    bins = np.arange(FIRST_KEPT, N_BINS)
    idx = pd.MultiIndex.from_product([ids, order, bins], names=["root_id", "condition_hash", "bin"])
    Z, ceil = {}, {}
    t = trials[trials.n_repeats == 10].set_index(["root_id", "condition_hash", "bin", "repeat"])
    for s in SIGNALS:
        a = mean.set_index(["root_id", "condition_hash", "bin"])[s].reindex(idx).to_numpy()
        a = a.reshape(len(ids), len(order), KB).astype(np.float64)
        assert not np.isnan(a).any()
        mu = a[:, :len(fit)].mean((1, 2), keepdims=True); sd = a[:, :len(fit)].std((1, 2), keepdims=True)
        Z[s] = (a - mu) / sd
        # noise ceiling on the test clips and scored bins
        ti = pd.MultiIndex.from_product([ids, test, bins, range(10)], names=["root_id", "condition_hash", "bin", "repeat"])
        x = t[s].reindex(ti).to_numpy()
        x = x.reshape(len(ids), len(test), KB, 10)[:, :, RB]
        odd, even = x[..., 1::2].mean(-1).reshape(len(ids), -1), x[..., 0::2].mean(-1).reshape(len(ids), -1)
        r = np.array([np.corrcoef(o, e)[0, 1] for o, e in zip(odd, even)])
        ceil[s] = 2 * r / (1 + r)
    return ids, len(fit), len(test), Z, ceil


def wiring(ids):
    syn = pd.read_parquet(ROOT / f"data/synapses_usable_v{VERSION}.parquet")
    syn = syn[(syn.pre_root_id != syn.post_root_id) & syn.pre_root_id.isin(ids) & syn.post_root_id.isin(ids)]
    e = syn.groupby(["pre_root_id", "post_root_id"]).agg(count=("synapse_id", "size"), size=("size", "sum")).reset_index()
    pre_usable = set(pd.read_parquet(ROOT / f"data/pairs_usable_v{VERSION}.parquet").pre_root_id)
    meta = pd.read_parquet(ROOT / f"data/l2l_neurons_v{VERSION}.parquet").set_index("root_id").loc[ids]
    return e, pre_usable, meta


# ---------------------------------------------------------------- matched-shuffle bins
def bin_keys(meta, pool_pos, target_pos, edges_rf, edges_d, n_ori, nrf, nd):
    """Integer bin key per (target, neuron) for neurons at pool_pos (indices into meta)."""
    m = meta.iloc[pool_pos]
    o = (m.pref_ori.to_numpy() // (180 / n_ori)).astype(int) % n_ori
    rx = np.digitize(m.readout_loc_x.to_numpy(), edges_rf[0][nrf])
    ry = np.digitize(m.readout_loc_y.to_numpy(), edges_rf[1][nrf])
    soma = meta[["soma_x_um", "soma_y_um", "soma_z_um"]].to_numpy()
    d = np.linalg.norm(soma[pool_pos] - soma[target_pos], axis=1)
    db = np.digitize(d, edges_d[nd])
    return ((o * 4 + rx) * 4 + ry) * 5 + db


def choose_bins(meta, pool, edges, ct):
    """Search the bin grid; return chosen config, per-edge fallback level, and the search table."""
    soma = meta[["soma_x_um", "soma_y_um", "soma_z_um"]].to_numpy()
    q = lambda v, n: np.quantile(v, np.linspace(0, 1, n + 1)[1:-1])
    rfx, rfy = meta.readout_loc_x.to_numpy()[pool], meta.readout_loc_y.to_numpy()[pool]
    nrf_all = sorted(set(GRID["n_rf"]) | {1})  # 1 = unbinned, used by the fallback ladder
    edges_rf = ({n: q(rfx, n) for n in nrf_all}, {n: q(rfy, n) for n in nrf_all})
    tg = np.unique(edges.t)
    dall = np.concatenate([np.linalg.norm(soma[pool] - soma[t], axis=1) for t in tg])
    edges_d = {n: q(dall, n) for n in sorted(set(GRID["n_dist"]) | {1})}

    def n_cand(cfg):
        out = np.empty(len(edges), dtype=int)
        for t, g in edges.groupby("t"):
            kp = bin_keys(meta, pool, t, edges_rf, edges_d, *cfg)
            kj = bin_keys(meta, g.j.to_numpy(), t, edges_rf, edges_d, *cfg)
            ok = (pool != t)
            for i, (row, j, k) in enumerate(zip(g.index, g.j, kj)):
                out[row] = np.sum(ok & (kp == k) & (ct[pool] == ct[j]))
        return out

    rows = []
    for no in GRID["n_ori"]:
        for nr in GRID["n_rf"]:
            for nd in GRID["n_dist"]:
                c = n_cand((no, nr, nd))
                rows.append(dict(n_ori=no, n_rf=nr, n_dist=nd, cells=no * nr * nr * nd,
                                 frac_ge5=(c >= MIN_CAND).mean(), median_cand=np.median(c)))
    search = pd.DataFrame(rows)
    ok = search[search.frac_ge5 >= CAND_FRAC].sort_values(["cells", "n_ori"], ascending=False)
    best = tuple(ok.iloc[0][["n_ori", "n_rf", "n_dist"]].astype(int))
    ladder = [best, (best[0], best[1], 1), (best[0], 1, 1), (1, 1, 1)]
    ladder_fine = [FINE] + ladder

    def levels(lad):
        level = np.full(len(edges), -1)
        for li, cfg in enumerate(lad):
            todo = level < 0
            if not todo.any():
                break
            level[todo & (n_cand(cfg) >= MIN_CAND)] = li
        level[level < 0] = len(lad) - 1
        return level
    return best, ladder, levels(ladder), ladder_fine, levels(ladder_fine), search, edges_rf, edges_d


def draw_shuffles(t, partners, pool, ct, keys_for, gen=None):
    """(N_SHUF, k) replacement indices. keys_for(j) -> boolean mask over pool of allowed candidates for partner j."""
    gen = gen or rng
    allowed = [np.flatnonzero(keys_for(j) & (pool != t)) for j in partners]  # indices into pool
    out = np.empty((N_SHUF, len(partners)), dtype=int)
    for s in range(N_SHUF):
        used = set()
        for i in gen.permutation(len(partners)):
            free = [x for x in allowed[i] if x not in used]
            pi = gen.choice(free if free else allowed[i])  # repeats only when the bin is exhausted
            out[s, i] = pool[pi]; used.add(pi)
    return out


def sigcorr_windows(c, t, partners, pool, ct):
    """Per partner: the +- window (starting at SC_WIN) that leaves >= MIN_CAND same-type candidates."""
    win = np.empty(len(partners))
    for i, j in enumerate(partners):
        same = (ct[pool] == ct[j]) & (pool != t)
        w = SC_WIN
        while np.sum(same & (np.abs(c[pool] - c[j]) <= w)) < MIN_CAND and w < 2:
            w += SC_STEP
        win[i] = w
    return win


# ---------------------------------------------------------------- fitting
def folds(n_fit):
    perm = rng.permutation(n_fit)
    return [np.sort(perm[k::N_FOLDS]) for k in range(N_FOLDS)]


def ols_fit_score(regs, y, n_fit, fold_idx):
    """regs: list of (S, C, KB) regressors; y: (C, KB). Lag by CV over fit clips; returns test r (S,), lag (S,)."""
    S = regs[0].shape[0]
    fit_all = np.arange(n_fit); test = np.arange(n_fit, y.shape[0])

    def design(rg, L, clips):
        n = rg[0].shape[0]
        D = [np.ones((n, len(clips) * len(RB)))] + [r[:, clips][:, :, RB - L].reshape(n, -1) for r in rg]
        return np.stack(D, -1)  # (rows, points, p)

    def solve(D, yv):
        G = np.einsum("snp,snq->spq", D, D) + 1e-9 * np.eye(D.shape[-1])
        return np.linalg.solve(G, np.einsum("snp,n->sp", D, yv)[..., None])[..., 0]

    sse = np.zeros((len(LAGS), S))
    for li, L in enumerate(LAGS):
        for f in fold_idx:
            tr = np.setdiff1d(fit_all, f)
            beta = solve(design(regs, L, tr), y[tr][:, RB].ravel())
            pred = np.einsum("snp,sp->sn", design(regs, L, f), beta)
            sse[li] += ((pred - y[f][:, RB].ravel()) ** 2).sum(1)
    lag = np.array(LAGS)[sse.argmin(0)]
    r = np.full(S, np.nan); yt = y[test][:, RB].ravel()
    for L in LAGS:
        rows = np.flatnonzero(lag == L)
        if not len(rows):
            continue
        sub = [rg[rows] for rg in regs]
        beta = solve(design(sub, L, fit_all), y[fit_all][:, RB].ravel())
        pred = np.einsum("snp,sp->sn", design(sub, L, test), beta)
        pc = pred - pred.mean(1, keepdims=True); yc = yt - yt.mean()
        r[rows] = (pc @ yc) / (np.linalg.norm(pc, axis=1) * np.linalg.norm(yc) + 1e-300)
    return r, lag


def ridge_fit_score(F, y, n_fit, fold_idx):
    """F: (k, C, KB) features (free weights). Lag and penalty by CV over fit clips; returns test r, lag, alpha."""
    fit_all = np.arange(n_fit); test = np.arange(n_fit, y.shape[0])
    X = lambda L, clips: F[:, clips][:, :, RB - L].reshape(F.shape[0], -1).T
    Y = lambda clips: y[clips][:, RB].ravel()

    def path(Xtr, ytr):
        mx, my = Xtr.mean(0), ytr.mean()
        U, s, Vt = np.linalg.svd(Xtr - mx, full_matrices=False)
        uy = U.T @ (ytr - my)
        B = Vt.T @ (s / (s ** 2 + ALPHAS[:, None]) * uy).T  # (k, n_alpha)
        return B, mx, my

    sse = np.zeros((len(LAGS), len(ALPHAS)))
    for li, L in enumerate(LAGS):
        for f in fold_idx:
            tr = np.setdiff1d(fit_all, f)
            B, mx, my = path(X(L, tr), Y(tr))
            sse[li] += (((X(L, f) - mx) @ B + my - Y(f)[:, None]) ** 2).sum(0)
    li, ai = np.unravel_index(sse.argmin(), sse.shape)
    B, mx, my = path(X(LAGS[li], fit_all), Y(fit_all))
    pred = (X(LAGS[li], test) - mx) @ B[:, ai] + my
    return np.corrcoef(pred, Y(test))[0, 1], LAGS[li], ALPHAS[ai]


# ---------------------------------------------------------------- stats
def boot_median_ci(v):
    v = v[np.isfinite(v)]
    b = np.median(v[rng.integers(0, len(v), (N_BOOT, len(v)))], axis=1)
    return np.median(v), *np.percentile(b, [2.5, 97.5])


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-targets", type=int, help="smoke test on the first N targets; writes nothing")
    args = ap.parse_args()
    t0 = time.time()
    ids, n_fit, n_test, Z, ceil = load()
    e, pre_usable, meta = wiring(ids)
    pos = {r: i for i, r in enumerate(ids)}
    area = meta.area.to_numpy(); ct = meta.cell_type.to_numpy()
    v1 = area == "V1"
    pool = np.flatnonzero(v1 & np.isin(ids, list(pre_usable)))
    e["t"] = e.post_root_id.map(pos); e["j"] = e.pre_root_id.map(pos)
    is_target = v1 & (ct == "23P")
    e = e[is_target[e.t]]
    n_p = e.groupby("t").j.nunique()
    targets = n_p.index[n_p >= MIN_PARTNERS].to_numpy()
    e = e[e.t.isin(targets)].reset_index(drop=True)
    print(f"{len(targets)} targets, {len(e)} partner edges, pool {len(pool)}; {time.time() - t0:.0f} s")

    best, ladder, level, ladder_fine, level_fine, search, edges_rf, edges_d = choose_bins(meta, pool, e, ct)
    e["level"] = level; e["level_fine"] = level_fine
    print("matched bins:", best, "fallback levels:", np.bincount(level, minlength=4),
          "fine:", np.bincount(level_fine, minlength=5))
    # fit-clip signal correlation with each target, per signal (z-scored on fit clips, so corr = mean product)
    zfit = {s: Z[s][:, :n_fit].reshape(len(ids), -1) for s in SIGNALS}
    sc_win = []

    rows = []
    run = targets[:args.max_targets] if args.max_targets else targets
    for ti, t in enumerate(run):
        g = e[e.t == t]
        partners = g.j.to_numpy(); w = {"count": g["count"].to_numpy(float), "size": g["size"].to_numpy(float)}
        deg = draw_shuffles(t, partners, pool, ct, lambda j: ct[pool] == ct[j])
        kp = {cfg: bin_keys(meta, pool, t, edges_rf, edges_d, *cfg) for cfg in ladder_fine}

        def mkeys_for(lad, lvl):
            def mk(j):
                cfg = lad[lvl[j]]
                return (kp[cfg] == bin_keys(meta, np.array([j]), t, edges_rf, edges_d, *cfg)[0]) & (ct[pool] == ct[j])
            return mk
        mat = draw_shuffles(t, partners, pool, ct, mkeys_for(ladder, dict(zip(partners, g.level))))
        fi = folds(n_fit)                                        # same rng sequence as run 1
        matf = draw_shuffles(t, partners, pool, ct, mkeys_for(ladder_fine, dict(zip(partners, g.level_fine))), rng2)
        sc_sets = {}
        for s in SIGNALS:
            c = zfit[s] @ zfit[s][t] / zfit[s].shape[1]
            win = dict(zip(partners, sigcorr_windows(c, t, partners, pool, ct)))
            sc_win += [dict(signal=s, t=t, j=j, win=win[j]) for j in partners]
            sc_sets[s] = draw_shuffles(t, partners, pool, ct,
                                       lambda j: (ct[pool] == ct[j]) & (np.abs(c[pool] - c[j]) <= win[j] + 1e-12), rng2)
        for s in SIGNALS:
            sets = np.vstack([partners[None], deg, mat, matf, sc_sets[s]])   # (1 + 4*N_SHUF, k)
            S = len(sets)
            M = np.zeros((S, len(ids)), bool); M[np.arange(S)[:, None], sets] = True; M[:, t] = True; M &= v1[None]
            Zf = Z[s].reshape(len(ids), -1)
            U = ((Zf[v1].sum(0)[None] - M.astype(float) @ Zf) / (v1.sum() - M.sum(1))[:, None]).reshape(S, -1, KB)
            y = Z[s][t]
            r_u, lag_u = ols_fit_score([U[:1]], y, n_fit, fi)
            r_rd1, lag_rd1, a1 = ridge_fit_score(Z[s][partners], y, n_fit, fi)
            r_rd2, lag_rd2, a2 = ridge_fit_score(np.concatenate([Z[s][partners], U[:1]]), y, n_fit, fi)
            for wn in WEIGHTINGS:
                W = np.zeros((S, len(ids)))
                np.add.at(W, (np.repeat(np.arange(S), len(partners)), sets.ravel()), np.tile(w[wn], S))
                X = (W @ Zf).reshape(S, -1, KB)
                for ver, regs, r_rd, lag_rd in (("wiring", [X], r_rd1, lag_rd1),
                                                ("wiring + unobserved", [X, U], r_rd2, lag_rd2)):
                    r, lag = ols_fit_score(regs, y, n_fit, fi)
                    row = dict(root_id=ids[t], signal=s, weighting=wn, version=ver, n_partners=len(partners),
                               ceiling=ceil[s][t], r_real=r[0], lag_real=lag[0],
                               r_ridge=r_rd, lag_ridge=lag_rd, r_u_only=r_u[0] if ver != "wiring" else np.nan)
                    for k, (_, col) in enumerate(SHUFFLES):
                        rs = r[1 + k * N_SHUF:1 + (k + 1) * N_SHUF]
                        row[col] = rs.mean(); row[col + "_p95"] = np.percentile(rs, 95)
                    rows.append(row)
        if ti % 20 == 0:
            print(f"  target {ti + 1}/{len(targets)}  {time.time() - t0:.0f} s")
    res = pd.DataFrame(rows)
    if args.max_targets:
        print(res[(res.signal == "deconv") & (res.weighting == "count")].drop(columns=["signal", "weighting"])
              .round(3).to_string())
        return
    res.to_parquet(ROOT / f"data/wiring_model_v{VERSION}.parquet")
    report(res, targets, e, pool, ct, best, ladder, ladder_fine, search, pd.DataFrame(sc_win), time.time() - t0)


# ---------------------------------------------------------------- report
SHUFFLES = [("degree shuffle", "r_degree"), ("matched shuffle", "r_matched"),
            ("matched shuffle, fine bins", "r_matched_fine"), ("signal-correlation shuffle", "r_sigcorr")]
MODELS = [("real", "r_real")] + SHUFFLES + [("ridge (free weights)", "r_ridge"),
                                           ("unobserved input only", "r_u_only")]
COLORS = {"real": "#2a78d6", "degree shuffle": "#eb6834", "matched shuffle": "#1baf7a",
          "signal-correlation shuffle": "#6250d6", "ridge (free weights)": "#eda100",
          "unobserved input only": "#e87ba4"}
VERSIONS = ["wiring", "wiring + unobserved"]


def summarize(d):
    from scipy.stats import binomtest
    d = d[d.ceiling > 0]
    f = lambda c: (d[c] / np.sqrt(d.ceiling)).to_numpy()
    out = {"n": len(d)}
    for name, c in MODELS:
        if d[c].notna().any():
            out[name] = boot_median_ci(f(c))
    for name, c in SHUFFLES + [("ridge (free weights)", "r_ridge")]:
        out[f"diff {name}"] = boot_median_ci(f("r_real") - f(c))
    out["diff gap change, fine minus main bins"] = boot_median_ci(f("r_matched") - f("r_matched_fine"))
    for name, c in SHUFFLES:
        k = int((d.r_real > d[c + "_p95"]).sum())
        out[f"beat {name}"] = (k, len(d), binomtest(k, len(d), 0.05, alternative="greater").pvalue)
    return out


def tables(res, s, wn):
    """Markdown tables for one signal x weighting, both model versions side by side."""
    fmt = lambda x: f"{x[0]:.3f} [{x[1]:.3f}, {x[2]:.3f}]"
    sm = {v: summarize(res[(res.signal == s) & (res.weighting == wn) & (res.version == v)]) for v in VERSIONS}
    L = [f"**{s}, {wn} weights** (n = {sm['wiring']['n']} targets)\n",
         "| median fraction of ceiling [95% CI] | wiring | wiring + unobserved |", "|:--|:--|:--|"]
    L += [f"| {name} | " + " | ".join(fmt(sm[v][name]) if name in sm[v] else "" for v in VERSIONS) + " |"
          for name, _ in MODELS]
    L += ["", "| paired difference: real minus | wiring | wiring + unobserved |", "|:--|:--|:--|"]
    L += [f"| {name} | " + " | ".join(fmt(sm[v]["diff " + name]) for v in VERSIONS) + " |"
          for name, _ in SHUFFLES + [("ridge (free weights)", None)]]
    L += [f"| *gap change, fine minus main bins* (matched minus matched-fine shuffle) | "
          + " | ".join(fmt(sm[v]["diff gap change, fine minus main bins"]) for v in VERSIONS) + " |"]
    L += ["", "| real > own shuffle 95th pct: k/n (fraction), one-sided binomial p vs. 0.05 | wiring | wiring + unobserved |",
          "|:--|:--|:--|"]
    L += [f"| {name} | " + " | ".join(f"{sm[v]['beat ' + name][0]}/{sm[v]['beat ' + name][1]} "
                                      f"({sm[v]['beat ' + name][0] / sm[v]['beat ' + name][1]:.2f}), "
                                      f"p = {sm[v]['beat ' + name][2]:.2g}" for v in VERSIONS) + " |"
          for name, _ in SHUFFLES]
    lags = {v: np.bincount(res[(res.signal == s) & (res.weighting == wn) & (res.version == v)].lag_real.astype(int),
                           minlength=3).tolist() for v in VERSIONS}
    L.append(f"\nLag chosen for real wiring (0/1/2 bins): wiring {lags['wiring']}, "
             f"wiring + unobserved {lags['wiring + unobserved']}.\n")
    return L


def report(res, targets, e, pool, ct, best, ladder, ladder_fine, search, scw, secs):
    np_ = e.groupby("t").j.nunique()
    lev = lambda col, lad: ", ".join(f"{c}: {n}" for c, n in zip(lad, np.bincount(e[col], minlength=len(lad))))
    L = [f"# Session 19: first wiring-model fit (v{VERSION}, auto-generated)\n",
         "Numbers only; no interpretation (owner review pending).\n",
         "## Setup\n",
         f"- **Targets:** {len(targets)} V1 23P neurons with >= {MIN_PARTNERS} recorded presynaptic partners in the "
         f"693-neuron response set. Partners per target: median {np_.median():.0f}, range {np_.min()}-{np_.max()}; "
         f"{len(e)} partner edges, {(~np.isin(e.j, pool)).sum()} of them from outside the V1 presynaptic pool "
         f"(HVA partners; their shuffle replacements are drawn from the V1 pool, as specified).",
         f"- **Pool for shuffles:** {len(pool)} V1 usable presynaptic neurons (axon extended), cell type matched: "
         + ", ".join(f"{k} {v}" for k, v in pd.Series(ct[pool]).value_counts().items()) + ".",
         f"- **Model:** z-scored responses (fit-clip mean and SD per neuron and signal); lag in {{0, 1, 2}} bins by "
         f"{N_FOLDS}-fold CV over the 90 fit clips (folds are whole clips); g, h, b by least squares; scored on the 6 "
         f"test clips, bins 6-19 (14 per clip, 84 points). Unobserved input u = mean of all V1 usable neurons except "
         f"the target and that model's partners (recomputed for every shuffle), at the same lag as x.",
         f"- **Ridge:** free weights on the real partners' responses (+ u in the second version); lag and penalty "
         f"(alpha in 1e-2..1e5, {len(ALPHAS)} values) chosen jointly by the same CV. Independent of the weighting.",
         f"- **Score:** test r / sqrt(noise ceiling), noise ceiling = Spearman-Brown-corrected split-half r (odd vs. "
         f"even of the 10 repeats) on the same test clips and bins. (Run 1 divided by the ceiling itself; rescored.) "
         f"Medians and median paired differences over targets, with bootstrap 95% CIs ({N_BOOT} resamples of "
         f"targets). The binomial test treats targets as independent, although many share partners.",
         f"- **Matched shuffle bins (main):** {best[0]} orientation bins ({180 // best[0]} deg) x {best[1]} x {best[1]} "
         f"RF-location bins (pool quantiles of readout_loc x, y) x {best[2]} soma-distance bins (quantiles of "
         f"target-to-pool distance), within cell type: the finest grid (>= 2 bins in every dimension; ties go to more "
         f"orientation bins) with >= {MIN_CAND} candidates for >= {CAND_FRAC:.0%} of partner edges. Edges per "
         f"fallback level (n_ori, n_rf, n_dist): {lev('level', ladder)}.",
         f"- **Matched shuffle bins (fine, sensitivity):** {FINE[0]} orientation bins ({180 // FINE[0]} deg) x "
         f"{FINE[1]} x {FINE[1]} RF x {FINE[2]} distance; edges per fallback level: {lev('level_fine', ladder_fine)}.",
         "- **Signal-correlation shuffle:** window per partner edge (+-, starting at 0.05, widened by 0.025 until >= 5 "
         "same-type candidates):"]
    for s in SIGNALS:
        w = scw[scw.signal == s].win
        L.append(f"  - {s}: {(w > SC_WIN + 1e-9).mean():.1%} of edges widened; median window {w.median():.3f}, "
                 f"90th pct {w.quantile(0.9):.3f}, max {w.max():.3f}.")
    L += [f"- Runtime {secs / 60:.0f} min.\n",
          "Grid search for the main bins (fraction of partner edges with >= 5 candidates), frac >= 0.75:\n",
          search[search.frac_ge5 >= 0.75].sort_values("cells", ascending=False).round(3).to_markdown(index=False), ""]
    for s in SIGNALS:
        cs = res[(res.signal == s)].drop_duplicates("root_id").ceiling
        L.append(f"Noise ceiling (Spearman-Brown reliability), {s}: median {cs.median():.3f}, {(cs <= 0).sum()} "
                 f"targets <= 0 (dropped from scored statistics), {(cs < 0.2).sum()} below 0.2.")
    L.append("")
    for s in SIGNALS:
        L.append(f"## {s}{' (sensitivity)' if s.startswith('fsub') else ''}\n")
        for wn in WEIGHTINGS:
            L += tables(res, s, wn)
    L.append("## Figure\n\n`figures/19_wiring_model.png`: per-target real vs. matched-shuffle score (count weights) and "
             "medians with 95% CIs, for deconv and deconv_resid. Fine-bin matched shuffle is in the tables only.\n")
    (ROOT / "notebooks/19_wiring_model.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))
    figure(res)


def figure_only():
    figure(pd.read_parquet(ROOT / f"data/wiring_model_v{VERSION}.parquet"))


def figure(res):
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(2, 3, figsize=(11, 6.6), gridspec_kw=dict(width_ratios=[1, 1, 1.8]))
    for row, s in enumerate(["deconv", "deconv_resid"]):
        for col, ver in enumerate(["wiring", "wiring + unobserved"]):
            d = res[(res.signal == s) & (res.weighting == "count") & (res.version == ver) & (res.ceiling > 0)]
            xr, yr = d.r_matched / np.sqrt(d.ceiling), d.r_real / np.sqrt(d.ceiling)
            lo, hi = np.percentile(np.r_[xr, yr], [1, 99]); lo, hi = min(lo, -0.1), max(hi, 1.0)
            lo, hi = max(lo, -1.0), min(hi, 1.5)
            ax = axes[row, col]
            ax.plot([lo, hi], [lo, hi], color="0.6", lw=0.8, zorder=0)
            ax.axhline(0, color="0.85", lw=0.6, zorder=0); ax.axvline(0, color="0.85", lw=0.6, zorder=0)
            ax.scatter(xr.clip(lo, hi), yr.clip(lo, hi), s=12, color=COLORS["real"], alpha=0.75,
                       edgecolor="#fcfcfb", linewidth=0.5)
            ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
            ax.set_xlabel("matched shuffle (fraction of ceiling)"); ax.set_ylabel("real wiring (fraction of ceiling)")
            n_out = ((xr < lo) | (xr > hi) | (yr < lo) | (yr > hi)).sum()
            ax.set_title(f"{s}, {ver}\n{len(d)} targets" + (f", {n_out} clipped to edge" if n_out else ""), fontsize=8)
        ax = axes[row, 2]
        xt, xl = [], []
        x = 0
        for ver in ["wiring", "wiring + unobserved"]:
            x_start = x
            d = res[(res.signal == s) & (res.weighting == "count") & (res.version == ver)]
            sm = summarize(d)
            for name, _ in MODELS:
                if name not in sm or name == "matched shuffle, fine bins":
                    continue
                m, a, b = sm[name]
                ax.bar(x, m, width=0.8, color=COLORS[name], edgecolor="#fcfcfb", linewidth=2)
                ax.errorbar(x, m, yerr=[[m - a], [b - m]], color="#0b0b0b", lw=0.9, capsize=2)
                xt.append(x); xl.append(name.replace(" (free weights)", "").replace("unobserved input only", "u only")
                          .replace("signal-correlation shuffle", "signal-corr. shuffle"))
                x += 1
            ax.text((x_start + x - 1) / 2, 1.0, ver, transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                    color="#52514e")
            x += 0.8
        ax.axhline(0, color="#0b0b0b", lw=0.6)
        ax.set_xticks(xt); ax.set_xticklabels(xl, rotation=40, ha="right")
        ax.set_ylabel("median fraction of ceiling (95% CI)")
        ax.set_title(f"{s}, count weights", fontsize=8, pad=14)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(ROOT / f"figures/19_wiring_model.{ext}", dpi=200)


if __name__ == "__main__":
    sys.exit(main())
