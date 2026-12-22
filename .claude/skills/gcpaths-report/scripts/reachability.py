#!/usr/bin/env python
"""Pairs with and without an optimal path, per run and window, with the reason and the residues concerned.

    python reachability.py --results results/gcpaths --nodes inputs/nodes.csv --endpoints inputs/endpoints.csv \
           [--runs run1 run2 ...] [--folder paths] --out reachability.csv

Reads <results>/<run>/<folder>/optimal_paths.parquet of every run (all sub-folders of --results that hold one, unless
--runs is given). A pair has no path when its source has no edge in the window, when its target has no edge, or when
the two lie in different pieces of the graph; the package records which.

Writes one row per run and window: pairs, pairs with a path and their share, the number of pairs lost for each reason,
the sources that reach no target and the targets that no source reaches (by name), and per target group the pairs
with a path. Prints what needs attention: windows without any path make every run value undefined.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd


def names(nodes, endpoints):
    """node -> a readable name: the endpoint name, else chain or segid with residue, else the node number."""
    out = {}
    if {"resname", "resid"} <= set(nodes.columns):
        lead = next((c for c in ("domain", "chain", "segid") if c in nodes.columns), None)
        for r in nodes.itertuples():
            out[r.node] = (f"{getattr(r, lead)} " if lead else "") + f"{str(r.resname).title()}{r.resid}"
    elif "node_id" in nodes.columns:
        out = dict(zip(nodes.node, nodes.node_id.astype(str)))
    if "name" in endpoints.columns:
        for r in endpoints.itertuples():
            out.setdefault(r.node, str(r.name))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", required=True, help="folder with one sub-folder per run")
    ap.add_argument("--nodes", required=True)
    ap.add_argument("--endpoints", required=True)
    ap.add_argument("--runs", nargs="*", help="run folders, in the order wanted (default: all that hold the table)")
    ap.add_argument("--folder", default="paths", help="output folder of the paths command (default: paths)")
    ap.add_argument("--out", required=True, help="CSV to write")
    a = ap.parse_args()

    root = Path(a.results)
    runs = a.runs or sorted(p.parent.parent.name for p in root.glob(f"*/{a.folder}/optimal_paths.parquet"))
    if not runs:
        sys.exit(f"no {a.folder}/optimal_paths.parquet below {root}")
    nodes = pd.read_csv(a.nodes, keep_default_na=False)
    ends = pd.read_csv(a.endpoints, keep_default_na=False)
    name = names(nodes, ends)
    label = lambda v: name.get(v, str(v))                                                             # noqa: E731
    group = dict(zip(ends.node, ends["group"])) if "group" in ends.columns else {}
    groups = [g for g in dict.fromkeys(ends["group"]) if g] if "group" in ends.columns else []

    rows = []
    for run in runs:
        o = pd.read_parquet(root / run / a.folder / "optimal_paths.parquet")
        for w, ow in o.groupby("window"):
            lost = ow[~ow.reachable]
            row = {"run": run, "window": int(w), "pairs": len(ow), "pairs_with_path": int(ow.reachable.sum()),
                   "share_with_path": float(ow.reachable.mean())}
            for reason, n in lost.unreachable_reason.value_counts().items():
                row[f"lost: {reason}"] = int(n)
            for role in ("source", "target"):          # the residues of one side that have no path at all
                dead = [v for v in sorted(lost[role].unique()) if not ow.reachable[ow[role] == v].any()]
                every = len(dead) == ow[role].nunique()
                row[f"{role}s_without_any_path"] = f"all {len(dead)} {role}s" if every and len(dead) > 3 \
                    else "; ".join(label(v) for v in dead)
            for g in groups:
                sel = ow.target.map(group) == g
                row[f"with_path: {g}"] = int(ow.reachable[sel].sum())
            rows.append(row)
    t = pd.DataFrame(rows).fillna({c: 0 for c in pd.DataFrame(rows).columns if c.startswith("lost: ")})
    for c in t.columns:
        if c.startswith("lost: "):
            t[c] = t[c].astype(int)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(a.out, index=False)

    total, have = int(t.pairs.sum()), int(t.pairs_with_path.sum())
    print(f"{len(runs)} runs, {len(t)} windows: {have:,} of {total:,} pairs have a path ({100 * have / total:.1f} %); "
          f"{int((t.pairs_with_path == t.pairs).sum())} windows are complete; written to {a.out}")
    empty = t[t.pairs_with_path == 0]
    for r in empty.itertuples():
        print(f"ATTENTION  {r.run}, window {r.window}: no pair has a path; every run value of this run is undefined")
    if len(empty):
        print("Find out why (count the edges that join the parts every path must cross) before any summary; "
              "see references/running.md, section 6.")
    low = t[(t.pairs_with_path > 0) & (t.share_with_path < 0.5)]
    for r in low.itertuples():
        print(f"note       {r.run}, window {r.window}: only {100 * r.share_with_path:.1f} % of the pairs have a path")
    sys.exit(0)


if __name__ == "__main__":
    main()
