"""Core-model feasibility: recorded, proofread presynaptic inputs per V1 target, and how many share a scan.

Usage: python scripts/core_input_census.py   (writes notebooks/16_core_input_census.md)
"""
import pandas as pd

V = "v1822"
u = pd.read_parquet(f"data/usable_set_{V}_s2.parquet").merge(
    pd.read_parquet(f"data/l2l_neurons_{V}.parquet")[["root_id", "area"]], on="root_id", how="left")
c = pd.read_parquet(f"data/coregistration_manual_v4_{V}.parquet")
c = c[c.score >= 0]  # same match rule as the usable set
scans = c.groupby("pt_root_id")[["session", "scan_idx"]].apply(lambda d: set(zip(d.session, d.scan_idx)))
p = pd.read_parquet(f"data/pairs_usable_{V}.parquet")
p = p[p.Nsyn > 0].copy()
p["same_scan"] = [bool(scans.get(a, set()) & scans.get(b, set())) for a, b in zip(p.pre_root_id, p.post_root_id)]
p = p.merge(u[["root_id", "area"]].rename(columns={"root_id": "post_root_id", "area": "post_area"}), on="post_root_id")
v = p[p.post_area == "V1"]

rows = []
for ct in ["23P", "4P"]:
    w = v[v.post_cell_type == ct]
    g = w.groupby("post_root_id").agg(n_in=("pre_root_id", "nunique"), n_same=("same_scan", "sum"))
    for k in [1, 3, 5, 10]:
        rows.append({"target": ct, "min inputs": k, "targets (any scan)": int((g.n_in >= k).sum()),
                     "targets (same scan)": int((g.n_same >= k).sum())})
    rows.append({"target": ct, "min inputs": "median", "targets (any scan)": g.n_in.median(),
                 "targets (same scan)": g.n_same.median()})
t = pd.DataFrame(rows)
frac = v.groupby("post_cell_type").same_scan.mean().loc[["23P", "4P"]].round(2)
with open("notebooks/16_core_input_census.md", "w") as f:
    f.write(f"# Session 16: core-model input census ({V}, auto-generated)\n\n"
            "Targets: V1 neurons in the usable set. Inputs: usable (proofread, manually co-registered, score >= 0) "
            "presynaptic neurons with >= 1 synapse onto the target. Same scan = pre and post share a (session, scan_idx).\n\n")
    f.write(t.to_markdown(index=False))
    f.write(f"\n\nFraction of connected pairs recorded in a shared scan: {frac.to_dict()}\n")
print(open("notebooks/16_core_input_census.md").read())
