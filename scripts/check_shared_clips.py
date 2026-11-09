"""Which stimulus clips were shown in every scan of the usable set? (core-model step 1)

Streams only the small trial/interval tables from the DANDI 000402 NWB files (remfile + h5py);
never downloads a whole file. Run from the repo root:

    .venv/bin/python scripts/check_shared_clips.py --inspect   # 1) print one file's layout
    .venv/bin/python scripts/check_shared_clips.py             # 2) tally clips across scans

Outputs: data/clips_by_scan_v1822.parquet, notebooks/17_shared_clips.md
"""
import argparse, re, sys
from pathlib import Path
from collections import Counter

import h5py
import numpy as np
import pandas as pd
import remfile
from dandi.dandiapi import DandiAPIClient

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from config import VERSION  # noqa: E402

DANDISET = "000402"
# columns that could identify a clip; confirm against --inspect output before trusting the tally
# --inspect (session 4 scan 7) showed natural-movie trials in /intervals/Clip with these id columns
CLIP_TABLE = "Clip"
ID_COLS = ("condition_hash", "movie_name", "short_movie_name")


def scan_assets():
    """{(session, scan_idx): content URL} for every NWB file in the dandiset."""
    out = {}
    with DandiAPIClient() as client:
        for a in client.get_dandiset(DANDISET).get_assets():
            m = re.search(r"ses-(\d+).*?scan-(\d+)", a.path)
            if m and a.path.endswith(".nwb"):
                out[(int(m[1]), int(m[2]))] = a.get_content_url(follow_redirects=1, strip_query=True)
    return out


def walk(group, prefix="", depth=0, max_depth=3):
    for k, v in group.items():
        if isinstance(v, h5py.Group):
            print("  " * depth + f"{prefix}{k}/")
            if depth < max_depth:
                walk(v, "", depth + 1, max_depth)
        else:
            print("  " * depth + f"{k}  shape={v.shape} dtype={v.dtype}")


def decode(x):
    x = np.asarray(x)
    if x.dtype.kind not in "SO":
        return x
    return np.array([v.decode("utf-8", "replace") if isinstance(v, bytes) else str(v) for v in x], dtype=object)


def interval_columns(f):
    """Every 1-D column of every table under /intervals (NWB trials/epochs live there)."""
    cols = {}
    if "intervals" not in f:
        return cols
    for tname, t in f["intervals"].items():
        if not isinstance(t, h5py.Group):
            continue
        for cname, d in t.items():
            if isinstance(d, h5py.Dataset) and d.ndim == 1:
                cols[f"{tname}/{cname}"] = decode(d[:])
    return cols


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inspect", action="store_true", help="print the layout of one usable-set file and exit")
    args = ap.parse_args()

    u = pd.read_parquet(f"data/usable_set_v{VERSION}_s2.parquet")
    usable_scans = sorted(set(zip(u.session.astype(int), u.scan_idx.astype(int))))
    assets = scan_assets()
    missing = [s for s in usable_scans if s not in assets]
    print(f"{len(assets)} NWB files; usable-set scans: {len(usable_scans)}; not found on DANDI: {missing}")

    if args.inspect:
        s = usable_scans[0]
        with h5py.File(remfile.File(assets[s]), "r") as f:
            print(f"\n=== session {s[0]} scan {s[1]} ===")
            walk(f, max_depth=2)
            for c, v in interval_columns(f).items():
                vals = Counter(v.tolist()) if v.dtype.kind in "UO" or len(np.unique(v)) < 200 else None
                print(f"\n{c}: n={len(v)} unique={len(np.unique(v))}" + (f" top={vals.most_common(5)}" if vals else ""))
        return

    rows = []
    for s in usable_scans:
        if s not in assets:
            continue
        with h5py.File(remfile.File(assets[s]), "r") as f:
            clip = f["intervals"][CLIP_TABLE]
            df = pd.DataFrame({c: decode(clip[c][:]) for c in ID_COLS})
        for c in ID_COLS:
            for val, n in df[c].value_counts().items():
                rows.append({"session": s[0], "scan_idx": s[1], "column": c, "value": str(val), "n_trials": int(n)})
        print(f"session {s[0]} scan {s[1]}: {len(df)} clip trials, {df.condition_hash.nunique()} distinct clips")

    t = pd.DataFrame(rows)
    t.to_parquet(f"data/clips_by_scan_v{VERSION}.parquet")
    n_scans = len([s for s in usable_scans if s in assets])
    lines = [f"# Session 17: stimulus clips shared across usable-set scans (v{VERSION}, auto-generated)\n",
             f"Scans: {n_scans} of {len(usable_scans)} usable-set scans found on DANDI {DANDISET}.\n"]
    for c, g in t.groupby("column"):
        per_val = g.groupby("value").agg(scans=("scan_idx", "size"), min_rep=("n_trials", "min"),
                                         max_rep=("n_trials", "max"))
        shared = per_val[per_val.scans == n_scans]
        lines.append(f"\n## `{c}`\n\n{len(per_val)} distinct values; {len(shared)} present in all {n_scans} scans.\n")
        if 0 < len(shared) <= 50:
            lines.append(shared.sort_values("min_rep", ascending=False).to_markdown())
    open("notebooks/17_shared_clips.md", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    sys.exit(main())
