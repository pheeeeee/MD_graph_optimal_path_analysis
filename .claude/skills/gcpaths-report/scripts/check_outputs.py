#!/usr/bin/env python
"""Checks of the input tables and of the package outputs of a gcpaths study, for any system.

    python check_outputs.py [--config study.json] [--runs RUN ...] [--inputs-only] [--out DIR]

Run it with --inputs-only before the first run, on the first run before the others are launched, and on all runs
before any summary. It reads study.json
(the runs, "inputs", "results", "top", "length.column"), the input tables and the ten output folders of every run.
It computes no path: check_summary.py does that. The checks:

  E1 edges       per run: the columns the package needs, whole numbers, node_i < node_j, nodes inside the node
                 table, no pair twice in a window, windows 0 to K-1 without a gap, 0 < gc < 1, and -ln(gc) equal to
                 the raw length column if study.json names one
                 Between runs: no two runs have the same edge table; pairs of runs in which most contacts carry
                 the same weight to the last digit are printed (independent simulations do not agree like that)
  E2 nodes       node = 0 to N-1, no empty part or domain, and what the stratified shuffle and the routes need
  E3 endpoints   sources and targets only, no residue twice, a group for every target or for none, and with a
                 target region (column module) every source outside it and every target inside
  E4 manifests   every folder has a manifest of the expected command; the settings are the planned ones and the same
                 in every run (edge length per folder, number of shuffles, the run name as shuffle key, stratified
                 or not, the rank of the router sets); the hashes and paths of the inputs are those of the input
                 tables of this study; every output file is there with the hash of its manifest; one package version
  E7 consistency the same pairs have a path with both lengths; a hop distance is a whole number and equals the steps
                 of the hop path; no weighted path has fewer steps; the betweenness table equals the observed values
                 of both shuffle tables; the entry shares of every pair sum to 1

Writes <out>/checks.csv (check, run, item, passed, detail) and prints the failed checks. Exit status 1 if one fails.
With --inputs-only the table is <out>/checks_inputs.csv, so that a later look at the inputs does not replace the
record of the output checks.
The notes on pairs of runs go to <out>/notes.csv as well as to the screen; describe_graphs.py says more about the
graph set. Default <out>: the check folder beside the summary folder, named after it (results/gcpaths_summary gives
results/gcpaths_check), so that a second study file in the same project has a check folder of its own. The table of
pairs with and without a path per window is made by reachability.py.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

FOLDERS = {  # folder: (command of the manifest, output files, settings that are fixed)
    "paths": ("paths", ["optimal_paths.parquet", "path_fractions.parquet"], {"length": "neg_ln_gc"}),
    "paths_hop": ("paths", ["optimal_paths.parquet", "path_fractions.parquet"], {"length": "unit"}),
    "betweenness": ("betweenness", ["betweenness.parquet"], {"length": "neg_ln_gc"}),
    "betweenness_hop": ("betweenness", ["betweenness.parquet"], {"length": "unit"}),
    "shuffle": ("shuffle", ["shuffle_residues.parquet", "shuffle_pairs.parquet", "shuffle_null.npz"], {"stratify": False}),
    "shuffle_stratified": ("shuffle", ["shuffle_residues.parquet", "shuffle_pairs.parquet", "shuffle_null.npz"],
                           {"stratify": True}),
    "knockout": ("knockout", ["knockout_windows.parquet", "knockout_run.parquet"], {"length": "neg_ln_gc"}),
    "routes": ("routes", ["routes.parquet", "route_shares.parquet", "occupancy.parquet", "occupancy_mean.parquet"],
               {"length": "neg_ln_gc"}),
    "routers": ("rank_routers", ["top_routers.csv"], {"length": "neg_ln_gc"}),
    "routers_hop": ("rank_routers", ["top_routers.csv"], {"length": "unit"}),
}
ROWS: list[dict] = []


def sha256(path, chunk=1 << 24):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while block := f.read(chunk):
            h.update(block)
    return h.hexdigest()


def check(name, run, item, ok, detail=""):
    ROWS.append({"check": name, "run": run, "item": item, "passed": bool(ok), "detail": str(detail)})
    return bool(ok)


def whole(values):
    a = np.asarray(values)
    return a.dtype.kind in "iu" or (a.dtype.kind == "f" and bool(np.all(np.isfinite(a)) and np.all(a == np.round(a))))


def input_file(inputs, run, name):
    """A node or endpoint table of its own in the folder of the run, else the shared one."""
    own = inputs / run / name
    return own if own.is_file() else inputs / name


def check_inputs(inputs, run, len_col):
    """E1 to E3 for one run; returns (edges, nodes, endpoints) or None if a table cannot be used."""
    path = inputs / run / "edges.parquet"
    if not check("E1 edges", run, "edges.parquet exists", path.is_file(), path):
        return None
    e = pd.read_parquet(path)
    nodes = pd.read_csv(input_file(inputs, run, "nodes.csv"), keep_default_na=False)
    ends = pd.read_csv(input_file(inputs, run, "endpoints.csv"), keep_default_na=False)
    need = {"window", "node_i", "node_j", "gc"}
    if not check("E1 edges", run, "columns window, node_i, node_j, gc", need <= set(e.columns), sorted(e.columns)):
        return None
    n = len(nodes)
    check("E2 nodes", run, "node numbers 0 to N-1 in this order",
          "node" in nodes.columns and np.array_equal(nodes.node.to_numpy(), np.arange(n)), f"{n} rows")
    for col in ("part", "domain"):
        check("E2 nodes", run, f"column {col}: present, no empty value",
              col in nodes.columns and (nodes[col].astype(str) != "").all(),
              "needed by the stratified shuffle" if col == "part" else "needed by the routes")
    check("E1 edges", run, "window, node_i and node_j are whole numbers (store them as integers)",
          all(whole(e[c]) and e[c].dtype.kind in "iu" for c in ("window", "node_i", "node_j")),
          {c: str(e[c].dtype) for c in ("window", "node_i", "node_j")})
    i, j, w = (e[c].to_numpy() for c in ("node_i", "node_j", "window"))
    check("E1 edges", run, "0 <= node_i < node_j < N", bool(((i >= 0) & (i < j) & (j < n)).all()))
    check("E1 edges", run, "no pair twice in a window", not e.duplicated(["window", "node_i", "node_j"]).any())
    k = int(w.max()) + 1 if len(e) else 0
    check("E1 edges", run, "windows 0 to K-1, each with edges", sorted(set(w.tolist())) == list(range(k)), f"K = {k}")
    gc = e.gc.to_numpy(dtype=float)
    check("E1 edges", run, "0 < gc < 1 on every edge", bool(np.isfinite(gc).all() and (gc > 0).all() and (gc < 1).all()),
          f"gc from {gc.min():.3g} to {gc.max():.6g}")
    if len_col:
        ok = len_col in e.columns
        if ok:
            raw = e[len_col].to_numpy(dtype=float)
            ok = bool((raw > 0).all() and np.allclose(-np.log(gc), raw, rtol=1e-9, atol=0))
        check("E1 edges", run, f"-ln(gc) equals the column {len_col} (relative 1e-9)", ok)
    check("E3 endpoints", run, "columns node and role; roles source and target only",
          {"node", "role"} <= set(ends.columns) and set(ends.role) == {"source", "target"}, sorted(set(ends.get("role", []))))
    check("E3 endpoints", run, "no residue twice, every node inside the node table",
          not ends.node.duplicated().any() and bool(((ends.node >= 0) & (ends.node < n)).all()))
    tg = ends[ends.role == "target"]
    group = tg["group"].astype(str) if "group" in tg.columns else pd.Series("", index=tg.index)
    check("E3 endpoints", run, "a group for every target or for none", bool((group != "").all() or (group == "").all()),
          f"{int((ends.role == 'source').sum())} sources, {len(tg)} targets, groups {sorted(set(group) - {''})}")
    if "module" in nodes.columns and (nodes.module.astype(str) != "").any():
        inside = (nodes.module.astype(str) != "").to_numpy()
        check("E3 endpoints", run, "target region: every source outside it, every target inside",
              not inside[ends.node[ends.role == "source"].to_numpy()].any() and inside[tg.node.to_numpy()].all())
    return e, nodes, ends


def compare_runs(tables):
    """E1 between runs: identical edge tables are an error; runs that share most weights are reported."""
    notes, runs = [], list(tables)
    for a in range(len(runs)):
        for b in range(a + 1, len(runs)):
            x, y = tables[runs[a]], tables[runs[b]]
            m = x.merge(y, on=["window", "node_i", "node_j"], suffixes=("_a", "_b"))
            same = int((m.gc_a == m.gc_b).sum())
            share = same / max(min(len(x), len(y)), 1)
            check("E1 edges", f"{runs[a]}, {runs[b]}", "the two runs do not have the same edge table",
                  not (len(x) == len(y) == len(m) == same), f"{same} of {len(m)} common edges with the same weight")
            if share > 0.5:
                notes.append(f"{runs[a]} and {runs[b]}: {same:,} of {len(m):,} common edges ({100 * share:.1f} % of the "
                             "smaller table) carry the same weight to the last digit")
    return notes


def check_manifests(results, inputs, run, top, shared):
    """E4 for one run. shared: settings and versions seen in the runs before, to compare with."""
    d = results / run
    hashes = {"edges": sha256(inputs / run / "edges.parquet"), "nodes": sha256(input_file(inputs, run, "nodes.csv")),
              "endpoints": sha256(input_file(inputs, run, "endpoints.csv"))}
    paths = {"edges": inputs / run / "edges.parquet", "nodes": input_file(inputs, run, "nodes.csv"),
             "endpoints": input_file(inputs, run, "endpoints.csv")}
    complete = True
    for folder, (command, files, fixed) in FOLDERS.items():
        mf = d / folder / "manifest.json"
        if not check("E4 manifests", run, f"{folder}: manifest.json exists", mf.is_file()):
            complete = False
            continue
        m = json.loads(mf.read_text())
        cfg = m.get("config", {})
        check("E4 manifests", run, f"{folder}: written by the command {command}",
              m.get("tool") == "gcpaths" and m.get("command") == command, m.get("command"))
        check("E4 manifests", run, f"{folder}: settings {fixed}", all(cfg.get(k) == v for k, v in fixed.items()), cfg)
        if command == "shuffle":
            check("E4 manifests", run, f"{folder}: the run name is the shuffle key", cfg.get("key") == run, cfg.get("key"))
            check("E4 manifests", run, f"{folder}: the same number of shuffles in every run and test",
                  shared.setdefault("n_shuffles", cfg.get("n_shuffles")) == cfg.get("n_shuffles"), cfg.get("n_shuffles"))
        if command == "rank_routers":
            check("E4 manifests", run, f"{folder}: ranked to the router-set size of study.json ({top})",
                  cfg.get("top") == top, cfg.get("top"))
        for key in ("tol", "seed", "eps"):
            if key in cfg:
                check("E4 manifests", run, f"{folder}: {key} as in the other runs and folders",
                      shared.setdefault(key, cfg[key]) == cfg[key], cfg[key])
        got = m.get("inputs", {})
        check("E4 manifests", run, f"{folder}: made from the input tables of this study (hashes)",
              all(got.get(k, {}).get("sha256") == v for k, v in hashes.items()))
        check("E4 manifests", run, f"{folder}: made from the input tables of this study (paths)",
              all(Path(got.get(k, {}).get("path", "")).resolve() == p.resolve() for k, p in paths.items()),
              "outputs copied in from another folder fail here even when the hashes agree")
        want = sorted(files + (["entry.parquet", "entry_mean.parquet"] if folder == "routes" and cfg.get("entry") else []))
        have = sorted(p.name for p in (d / folder).iterdir() if p.name != "manifest.json")
        ok = have == want and sorted(m.get("outputs", {})) == want
        ok = ok and all(sha256(d / folder / f) == m["outputs"][f]["sha256"] for f in want)
        check("E4 manifests", run, f"{folder}: the output files, with the hashes of the manifest", ok, have)
        check("E4 manifests", run, f"{folder}: the same package version in every run and folder",
              shared.setdefault("version", m.get("version")) == m.get("version"), m.get("version"))
    return complete


def check_consistency(results, run, n_nodes):
    """E7 for one run."""
    d = results / run
    p = pd.read_parquet(d / "paths" / "optimal_paths.parquet")
    h = pd.read_parquet(d / "paths_hop" / "optimal_paths.parquet")
    key = ["window", "source", "target"]
    same = np.array_equal(p[key].to_numpy(), h[key].to_numpy())
    check("E7 consistency", run, "the same pairs, and the same pairs with a path, with both lengths",
          same and np.array_equal(p.reachable.to_numpy(), h.reachable.to_numpy()))
    hr, pr = h[h.reachable], p[p.reachable]
    check("E7 consistency", run, "hop distance: a whole number, equal to the steps of the hop path",
          whole(hr.length) and np.array_equal(hr.length.to_numpy().astype(int), hr.n_steps.to_numpy()))
    if same:
        check("E7 consistency", run, "no weighted path has fewer steps than the hop distance",
              bool((pr.n_steps.to_numpy() >= hr.n_steps.to_numpy()).all()))
    check("E7 consistency", run, "every stored path runs from its source to its target with the stated steps",
          all(len(x) == n + 1 and x[0] == s and x[-1] == t for x, n, s, t in zip(pr.path, pr.n_steps, pr.source, pr.target)))
    b = pd.read_parquet(d / "betweenness" / "betweenness.parquet").set_index(["window", "node"]).betweenness
    k = int(p.window.max()) + 1
    check("E7 consistency", run, "betweenness: one row per window and residue, and the run rows",
          len(b) == (k + 1) * n_nodes, f"{len(b)} rows")
    for folder in ("shuffle", "shuffle_stratified"):
        s = pd.read_parquet(d / folder / "shuffle_residues.parquet").set_index(["window", "node"]).B_obs
        a, c = b.reindex(s.index).to_numpy(dtype=float), s.to_numpy(dtype=float)
        check("E7 consistency", run, f"{folder}: the observed values equal the betweenness table",
              len(s) == len(b) and np.array_equal(np.isnan(a), np.isnan(c)) and bool(np.nanmax(np.abs(a - c), initial=0) <= 1e-12))
    entry = d / "routes" / "entry.parquet"
    if entry.is_file():
        e = pd.read_parquet(entry)
        tot = e.groupby(["window", "source", "target"]).share.sum()
        check("E7 consistency", run, "the entry shares of every pair sum to 1",
              len(tot) == len(pr) and bool(np.allclose(tot.to_numpy(), 1.0, atol=1e-12)))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", default="study.json", help="the study file (default: study.json in this folder)")
    ap.add_argument("--runs", nargs="+", help="runs to check (default: all runs of the study file)")
    ap.add_argument("--inputs-only", action="store_true", help="E1 to E3 only: before any run exists")
    ap.add_argument("--out", type=Path, help="folder for checks.csv (default: the check folder beside the summary folder)")
    args = ap.parse_args()
    path = Path(args.config).resolve()
    cfg = json.loads(path.read_text())
    root = path.parent
    inputs = root / cfg.get("inputs", "data/gcpaths_inputs")
    results = root / cfg.get("results", "results/gcpaths")
    summary = root / cfg.get("summary", "results/gcpaths_summary")
    stem = summary.name[:-len("_summary")] if summary.name.endswith("_summary") else summary.name
    out = args.out or summary.parent / f"{stem}_check"
    if results.resolve() == out.resolve() or results.resolve() in out.resolve().parents:
        raise SystemExit(f"{out} lies inside the folder of the package outputs; give another folder with --out")
    runs = args.runs or [r["run"] for r in cfg["runs"]]
    shared, edge_tables = {}, {}
    for run in runs:
        tables = check_inputs(inputs, run, cfg.get("length", {}).get("column"))
        if tables is not None:
            edge_tables[run] = tables[0][["window", "node_i", "node_j", "gc"]]
        if tables is None or args.inputs_only:
            continue
        if not check("E4 manifests", run, "the result folder of the run exists", (results / run).is_dir()):
            continue
        if check_manifests(results, inputs, run, int(cfg.get("top", 20)), shared):
            check_consistency(results, run, len(tables[1]))
    notes = compare_runs(edge_tables)
    t = pd.DataFrame(ROWS)
    out.mkdir(parents=True, exist_ok=True)
    table = out / ("checks_inputs.csv" if args.inputs_only else "checks.csv")
    t.to_csv(table, index=False)
    pd.DataFrame({"note": notes}).to_csv(out / "notes.csv", index=False)
    bad = t[~t.passed]
    for r in bad.itertuples():
        print(f"FAILED {r.check} | {r.run} | {r.item} | {r.detail}")
    for note in notes:
        print("NOTE", note + ": are these independent simulations? (references/pitfalls.md, runs that agree too well)")
    print(f"{len(t)} checks on {len(runs)} runs, {len(bad)} failed -> {table}")
    if not args.inputs_only:
        print(f"package version {shared.get('version')}, {shared.get('n_shuffles')} shuffles per window and test")
    sys.exit(1 if len(bad) else 0)


if __name__ == "__main__":
    main()
