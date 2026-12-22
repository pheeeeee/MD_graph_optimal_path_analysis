#!/usr/bin/env python
"""What the graphs of a study look like, before any path is computed.

    python describe_graphs.py [--config study.json] [--runs RUN ...] [--columns COLUMN ...] [--out DIR]

Run it at stage 3, when the input tables pass check_outputs.py --inputs-only and before the first run: the column
`part` of nodes.csv decides the classes of the stratified shuffle and cannot change once runs exist. The script
reads study.json (inputs, runs, length.column, labels), nodes.csv, the label table, endpoints.csv and the edge table
of every run. It needs no output of the package and computes no path.

Writes into <out> (default: the check folder beside the summary folder, as check_outputs.py):

  graph_runs.csv     one row per run: windows; edges per window; distinct contacts and how many of them are in every
                     window; residues without an edge; connected parts of the graph; the pairs of a source and a
                     target that are connected (fewest and most per window), the windows in which all of them are
                     and those in which none is; the edge length (smallest, 5 %, median, 95 %, largest);
                     distinct lengths; the most frequent length, how often it occurs and whether it is the smallest
                     or the largest length of the run
  graph_classes.csv  one row per run and grouping of the residues, and their mean over the runs: edges inside a
                     group and between groups, their median lengths, the ratio between/inside, and `explained`, the
                     share of the variance of ln(length) that the two classes (inside, between) explain. Groupings:
                     the columns part, chain (else segid), domain and class that nodes.csv or the label table hold,
                     and those named with --columns. The stratified shuffle of the package shuffles the edges
                     inside a `part` and the edges between parts separately, so the grouping whose two classes
                     differ most is the one that makes that test say something (references/inputs.md, section 3)
  graph_groups.csv   one row per run, grouping and pair of groups: edges and median length
  graph_pairs.csv    one row per pair of runs: contact-windows of each, in common, whether the two runs have the
                     same contacts in every common window, and the common edges with the same weight to the last
                     digit
  graph_notes.csv    what needs a sentence in the plan and in the report; also printed. A note is not a failed
                     check: it is a property of the graph set that changes what the report may say
                     (references/pitfalls.md says what to do with each kind)

Kinds of notes: `same weights` (two runs share most weights: not independent simulations), `same contacts` (runs
with one contact list: the contacts are not a result of the runs), `repeated length` (one value on many edges, for
example a limit set when the graphs were built), `few lengths` (so few distinct values that optimal paths will tie),
`ends apart` (windows in which some source is not connected to some target: those pairs will have no path), `no
path` (a window in which no source is connected to any target: the run cannot be summarized), `no edge` (an end
residue without any edge in a window), `classes` (the two classes of `part` do not differ in length, or another
grouping separates the lengths better).
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

KEY = ["window", "node_i", "node_j"]
NOTES: list[dict] = []


def note(kind, runs, text):
    NOTES.append({"kind": kind, "runs": runs, "note": text})


def groupings(inputs, labels, more):
    """{name: one label per node} for every grouping to look at, without a grouping that repeats an earlier one."""
    nodes = pd.read_csv(inputs / "nodes.csv", dtype=str, keep_default_na=False)
    if labels:
        extra = pd.read_csv(labels, dtype=str, keep_default_na=False)
        if len(extra) != len(nodes) or "node" not in extra.columns or extra.node.tolist() != nodes.node.tolist():
            raise SystemExit(f"{labels}: need one row per residue in the order of nodes.csv, with the column node")
        for c in extra.columns:
            if c != "node":
                nodes[c] = extra[c].to_numpy()
    wanted = ["part", "chain" if "chain" in nodes.columns else "segid", "domain", "class"] + list(more)
    missing = [c for c in more if c not in nodes.columns]
    if missing:
        raise SystemExit(f"--columns: no column {missing} in nodes.csv or in the label table")
    found, same = {}, {}
    for c in dict.fromkeys(wanted):
        if c not in nodes.columns or (nodes[c] == "").any() or nodes[c].nunique() < 2:
            continue
        codes = pd.factorize(nodes[c])[0]
        twin = next((k for k, v in found.items() if np.array_equal(pd.factorize(v)[0], codes)), None)
        if twin:
            same[twin] = same.get(twin, []) + [c]
        else:
            found[c] = nodes[c].to_numpy()
    return nodes, found, same


def describe_run(run, e, n_nodes, sources, targets):
    """One row of graph_runs.csv."""
    length, w = e.length.to_numpy(), e.window.to_numpy()
    K = int(w.max()) + 1
    per_window = np.bincount(w, minlength=K)
    contacts = e.groupby(["node_i", "node_j"]).size()
    isolated, parts, connected, bare = [], [], [], []
    ends = np.concatenate([sources, targets])
    for k in range(K):
        x = e[w == k]
        i, j = x.node_i.to_numpy(), x.node_j.to_numpy()
        has = np.zeros(n_nodes, dtype=bool)
        has[i] = has[j] = True
        isolated.append(int((~has).sum()))
        graph = coo_matrix((np.ones(len(x)), (i, j)), shape=(n_nodes, n_nodes))
        label = connected_components(graph, directed=False)[1]
        parts.append(len(set(label[has].tolist())))
        together = np.equal.outer(label[sources], label[targets]) & np.logical_and.outer(has[sources], has[targets])
        connected.append(int(together.sum()))
        bare += [(k, int(v)) for v in ends[~has[ends]]]
    values, counts = np.unique(length, return_counts=True)
    top = int(counts.argmax())
    where = "smallest" if top == 0 else "largest" if top == len(values) - 1 else "inside the range"
    row = {"run": run, "windows": K, "edges": len(e), "edges_window_min": int(per_window.min()),
           "edges_window_max": int(per_window.max()), "contacts": len(contacts),
           "contacts_in_every_window": int((contacts == K).sum()), "residues": n_nodes,
           "residues_without_edge_min": min(isolated), "residues_without_edge_max": max(isolated),
           "connected_parts_min": min(parts), "connected_parts_max": max(parts),
           "pairs": len(sources) * len(targets), "pairs_connected_min": min(connected),
           "pairs_connected_max": max(connected),
           "windows_with_all_pairs_connected": sum(c == len(sources) * len(targets) for c in connected),
           "windows_without_connected_pair": sum(c == 0 for c in connected), "length_min": length.min(),
           "length_q05": np.quantile(length, 0.05), "length_median": np.median(length),
           "length_q95": np.quantile(length, 0.95), "length_max": length.max(), "distinct_lengths": len(values),
           "most_frequent_length": values[top], "most_frequent_count": int(counts[top]), "most_frequent_is": where}
    return row, bare


def class_rows(run, e, found):
    """Rows of graph_classes.csv and graph_groups.csv for one run."""
    x = np.log(e.length.to_numpy())
    i, j = e.node_i.to_numpy(), e.node_j.to_numpy()
    classes, pairs = [], []
    for name, label in found.items():
        a, b = label[i], label[j]
        inside = a == b
        n_in, n_out = int(inside.sum()), int((~inside).sum())
        if n_in and n_out:
            between = n_in * (x[inside].mean() - x.mean()) ** 2 + n_out * (x[~inside].mean() - x.mean()) ** 2
            total = float(((x - x.mean()) ** 2).sum())
            explained = between / total if total > 0 else math.nan
            med_in, med_out = float(np.median(e.length[inside])), float(np.median(e.length[~inside]))
        else:
            explained = math.nan
            med_in = float(np.median(e.length[inside])) if n_in else math.nan
            med_out = float(np.median(e.length[~inside])) if n_out else math.nan
        classes.append({"run": run, "grouping": name, "groups": len(set(label.tolist())), "edges_inside": n_in,
                        "edges_between": n_out, "median_inside": med_in, "median_between": med_out,
                        "ratio_between_inside": med_out / med_in if n_in and n_out else math.nan,
                        "explained": explained})
        order = {g: k for k, g in enumerate(dict.fromkeys(label.tolist()))}
        first = np.where(np.vectorize(order.get)(a) <= np.vectorize(order.get)(b), a, b)
        second = np.where(first == a, b, a)
        t = pd.DataFrame({"group_a": first, "group_b": second, "length": e.length.to_numpy()})
        g = t.groupby(["group_a", "group_b"], sort=False).length.agg(["size", "median"]).reset_index()
        g = g.assign(ka=g.group_a.map(order), kb=g.group_b.map(order)).sort_values(["ka", "kb"])
        pairs += [{"run": run, "grouping": name, "group_a": r.group_a, "group_b": r.group_b, "edges": int(r.size),
                   "median_length": float(r.median)} for r in g.itertuples(index=False)]
    return classes, pairs


def compare_runs(tables):
    """Rows of graph_pairs.csv, with the notes on runs that share weights or contact lists."""
    rows, runs = [], list(tables)
    for a in range(len(runs)):
        for b in range(a + 1, len(runs)):
            x, y = tables[runs[a]], tables[runs[b]]
            common_windows = min(int(x.window.max()), int(y.window.max())) + 1
            xs, ys = x[x.window < common_windows], y[y.window < common_windows]
            m = xs.merge(ys, on=KEY, suffixes=("_a", "_b"))
            same_contacts = len(m) == len(xs) == len(ys)
            same = int((m.gc_a == m.gc_b).sum())
            share = same / max(min(len(x), len(y)), 1)
            rows.append({"run_a": runs[a], "run_b": runs[b], "edges_a": len(x), "edges_b": len(y),
                         "common_windows": common_windows, "common_edges": len(m), "same_contacts": same_contacts,
                         "same_weight": same, "share_of_smaller": share})
            if share > 0.5:
                note("same weights", f"{runs[a]}, {runs[b]}",
                     f"{same:,} of {len(m):,} common edges ({100 * share:.1f} % of the smaller table) carry the same "
                     f"weight to the last digit; {len(m) - same:,} differ. Independent simulations do not agree like "
                     "this: one run was derived from the other, or a file was copied")
    t = pd.DataFrame(rows)
    if len(t) and t.same_contacts.all() and len(runs) > 1:
        note("same contacts", "all runs", f"all {len(runs)} runs have the same contacts in every common window: the "
             "list of contacts is not a result of the runs, and the hop graph is one graph for all of them")
    else:
        for r in t[t.same_contacts].itertuples() if len(t) else []:
            note("same contacts", f"{r.run_a}, {r.run_b}", "the two runs have the same contacts in every common window")
    return t


def class_notes(classes, same):
    """Notes on the classes of the stratified shuffle from the mean over the runs."""
    mean = classes.groupby("grouping", sort=False)[["explained", "ratio_between_inside"]].mean()
    if "part" not in mean.index:                               # no column part, an empty value, or one class only
        note("classes", "all runs", "the column `part` of nodes.csv does not split the residues into two or more "
             "classes: the stratified shuffle then repeats the plain one")
        return mean
    part = mean.explained["part"]
    twins = f" (the same grouping as {', '.join(same['part'])})" if same.get("part") else ""
    if not part >= 0.01:
        note("classes", "all runs", f"edges inside a part and between parts{twins} do not differ in length (explained "
             f"share {part:.3f}): with these classes the stratified shuffle repeats the plain one")
    for name, value in mean.explained.items():
        if name != "part" and value >= max(2 * part, part + 0.05):
            note("classes", "all runs", f"the grouping `{name}` separates the edge lengths better than `part`{twins}: "
                 f"explained share {value:.3f} against {part:.3f}, median length between/inside "
                 f"{mean.ratio_between_inside[name]:.2f} against {mean.ratio_between_inside['part']:.2f}. Decide "
                 "before the first run which of them is `part`")
    return mean


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", default="study.json", help="the study file (default: study.json in this folder)")
    ap.add_argument("--runs", nargs="+", help="runs to describe (default: all runs of the study file)")
    ap.add_argument("--columns", nargs="+", default=[], help="further columns of nodes.csv or of the label table to "
                    "try as a grouping of the residues")
    ap.add_argument("--out", type=Path, help="folder for the tables (default: the check folder beside the summary folder)")
    args = ap.parse_args()
    path = Path(args.config).resolve()
    cfg, root = json.loads(path.read_text()), path.parent
    inputs = root / cfg.get("inputs", "data/gcpaths_inputs")
    results = (root / cfg.get("results", "results/gcpaths")).resolve()
    summary = root / cfg.get("summary", "results/gcpaths_summary")
    stem = summary.name[:-len("_summary")] if summary.name.endswith("_summary") else summary.name
    out = (args.out or summary.parent / f"{stem}_check").resolve()
    if out == results or results in out.parents:
        raise SystemExit(f"{out} lies inside the folder of the package outputs; give another folder with --out")
    runs = args.runs or [r["run"] for r in cfg["runs"]]
    len_col = cfg.get("length", {}).get("column")
    labels = root / cfg["labels"] if cfg.get("labels") else None
    nodes, found, same = groupings(inputs, labels, args.columns)
    ends = pd.read_csv(inputs / "endpoints.csv", keep_default_na=False)
    sources, targets = (ends.node[ends.role == r].to_numpy(dtype=int) for r in ("source", "target"))
    name = lambda v: " ".join(str(nodes[c][v]) for c in ("domain", "resname", "resid") if c in nodes.columns) or str(v)  # noqa: E731

    run_rows, classes, pairs, tables = [], [], [], {}
    for run in runs:
        e = pd.read_parquet(inputs / run / "edges.parquet")
        e["length"] = e[len_col].to_numpy(dtype=float) if len_col else -np.log(e.gc.to_numpy(dtype=float))
        tables[run] = e[KEY + ["gc"]]
        row, bare = describe_run(run, e, len(nodes), sources, targets)
        run_rows.append(row)
        c, g = class_rows(run, e, found)
        classes, pairs = classes + c, pairs + g
        K, n = row["windows"], len(e)
        if row["most_frequent_count"] >= max(5, math.ceil(0.005 * n)):
            place = {"smallest": "the smallest length of the run", "largest": "the largest length of the run",
                     "inside the range": "a value inside the range"}[row["most_frequent_is"]]
            note("repeated length", run, f"{row['most_frequent_count']:,} of {n:,} edges carry exactly the length "
                 f"{row['most_frequent_length']:.6g}, {place}: a limit or a rounding of the graph construction?")
        if row["distinct_lengths"] < 0.5 * n:
            note("few lengths", run, f"{row['distinct_lengths']:,} distinct lengths on {n:,} edges: optimal paths will "
                 "tie, and the summary needs one optimal path per pair")
        if row["windows_without_connected_pair"]:
            note("no path", run, f"in {row['windows_without_connected_pair']} of {K} windows no source is connected to "
                 "any target: the run cannot be summarized (references/running.md, missing paths)")
        elif row["windows_with_all_pairs_connected"] < K:
            note("ends apart", run, f"in {K - row['windows_with_all_pairs_connected']} of {K} windows some source is "
                 f"not connected to some target: {row['pairs_connected_min']} to {row['pairs_connected_max']} of "
                 f"{row['pairs']} pairs per window are connected, the others will have no path")
        if bare:
            listed = ", ".join(f"{name(v)} (window {k})" for k, v in bare[:6]) + (", ..." if len(bare) > 6 else "")
            note("no edge", run, f"{len(bare)} cases of an end residue without any edge in a window: {listed}")
    pair_table = compare_runs(tables)
    classes = pd.DataFrame(classes, columns=["run", "grouping", "groups", "edges_inside", "edges_between",
                                             "median_inside", "median_between", "ratio_between_inside", "explained"])
    mean = class_notes(classes, same)
    if len(classes):
        over = classes.groupby("grouping", sort=False).mean(numeric_only=True).reset_index().assign(run="mean of the runs")
        classes = pd.concat([classes, over[classes.columns]], ignore_index=True)
        classes.insert(2, "same_as", classes.grouping.map(lambda g: ", ".join(same.get(g, []))))

    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(run_rows).to_csv(out / "graph_runs.csv", index=False)
    classes.to_csv(out / "graph_classes.csv", index=False)
    pd.DataFrame(pairs).to_csv(out / "graph_groups.csv", index=False)
    pair_table.to_csv(out / "graph_pairs.csv", index=False)
    pd.DataFrame(NOTES, columns=["kind", "runs", "note"]).to_csv(out / "graph_notes.csv", index=False)

    pd.set_option("display.width", 220, "display.max_columns", 30)
    show = ["run", "windows", "edges", "contacts", "residues_without_edge_max", "connected_parts_max", "pairs",
            "pairs_connected_min", "length_min", "length_median", "length_max", "most_frequent_count"]
    print(pd.DataFrame(run_rows)[show].to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    if len(mean):
        print("\nedges inside a group and between groups, mean of the runs (explained: share of the variance of "
              "ln(length))")
        t = classes[classes.run == "mean of the runs"].drop(columns="run")
        print(t.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    for n in NOTES:
        print(f"NOTE {n['kind']} | {n['runs']} | {n['note']}")
    print(f"{len(runs)} runs, {len(NOTES)} notes -> {out}")


if __name__ == "__main__":
    main()
