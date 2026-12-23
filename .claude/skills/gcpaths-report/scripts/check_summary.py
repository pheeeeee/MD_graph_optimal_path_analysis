#!/usr/bin/env python
"""Independent check of the summary tables of a gcpaths study: the optimal paths computed again, for any system.

    python check_summary.py [--config study.json] [--runs RUN ...] [--summary DIR]

summarize.py counts and averages the paths that the package stored. This script takes nothing from either: it
imports no function of summarize.py and shares none with it, and it opens no output of the package. From the edge
tables it computes the optimal paths again with NetworkX, builds the summary quantities from them with its own code
(definitions: references/summary-tables.md) and compares them with the tables that summarize.py wrote.

Reads:
  study.json                     as summarize.py; used here: inputs, summary, runs with their condition, conditions,
                                 length.column, length.kbt, class_order, edge_classes, module_groups, labels
  <inputs>/nodes.csv             node, domain; optional module (target region), class (else part) for the classes of
                                 edges, region (named regions), chain (else segid)
  the table "labels"             optional: node and class, region or chain, which then replace those of nodes.csv
  <inputs>/endpoints.csv         node, role; optional group
  <inputs>/<run>/edges.parquet   window, node_i, node_j, gc [, the raw length]
  <summary>/                     the tables named below and no other file; nothing under <results>/

Computed again, for every run of --runs (default: all runs of study.json) and every window: the optimal path of
every pair of a source and a target with Dijkstra's algorithm on the edge lengths (the column length.column if
study.json names one, otherwise -ln gc), and its hop distance with a breadth-first search. All counts follow one
path per pair. That a pair has no second optimal path is verified: no residue of its path may be reached at its
distance from the source over two edges (lengths within 1e-9 * max(1, longest path of the window) are equal).
The weakest step of a path is its longest edge, and the first of them if several are equally long.

Compared (absolute 1e-9 for shares, counts and steps, relative 1e-9 for lengths; where a table has an empty cell,
this script must have no value either):
  paths.csv               window and run rows: pairs, pairs_with_path, share_with_path, share_h0, h_mean,
                          share_c_ge_0.5, the soft_* share of every class of edges, n_median, n_max, n_min_median,
                          c_median, soft_ties; d_min, the d quantiles, d_max, d_window_median_min and _max, and the
                          K_ columns of these (length.kbt / d)
  routers_runs.csv        B of the run and B_w<k> of every window, for the residues that are no ends
  end_residues.csv        the same for the sources and targets (the pairs that end at the residue are left out)
  routers_groups.csv      b of every target group                                  (only with target groups)
  regions.csv             share of every domain and of every named region
  edges.csv               f and q; the length of the edge in every window; the class of the edge
  entry_exit.csv          the share of every kind of row                           (only with a target region)
  crossings.csv           u of every first crossing; the class of the edge         (only with a target region)
The rows of a condition are compared when all its runs were computed again: in paths.csv the pairs of all its windows
together and, for the shares, the mean, the smallest and the largest of its runs; in the other tables the mean over
the runs and the columns _run_min and _run_max where a table has them, with B in routers_conditions.csv. A window in
which a target group has no pair with a path is left out of the run value of that group, and a run without a value
out of the condition value.

Not computed again: ranks and router sets; B of the hop graph; edges_summary.csv; in edges.csv the columns
windows_edge, len_min, len_median and len_max, in crossings.csv all lengths; routes and occupancy; the shuffle tests
and the knockouts; the changes between conditions, the comparison tables and numbers.csv; the columns that only
repeat a label of the input tables.

Writes <summary>/check_summary.csv (check, item, passed, detail) and prints the number of checks that passed and
failed. Exit status 1 if a check fails.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

ABS, REL = 1e-9, 1e-9                                                      # agreement: absolute, relative (lengths)
TIE = 1e-9                             # path lengths of a window within TIE * max(1, longest path) count as equal
SAME = 1e-12                           # two steps of a path are equally long within this relative difference
D_QUANTILES = {"d_q05": 0.05, "d_q25": 0.25, "d_median": 0.5, "d_q75": 0.75, "d_q95": 0.95}
D_COLUMNS = ["d_min", *D_QUANTILES, "d_max", "d_window_median_min", "d_window_median_max"]
PAIR_COLUMNS = ["pairs", "pairs_with_path", "n_median", "n_max", "n_min_median", "c_median", "soft_ties"]
OWN, OWN_GROUP = "entry through the module of the target", "entry through the module group of the target"
SEVERAL = "more than one edge into the target region"
SHARE_TABLES = (                       # table, columns that identify a row after the group, column, counts behind it
    ("routers_groups", ["node"], "b", "b"),
    ("regions", ["domain", "element"], "share", "region"),
    ("edges", ["node_i", "node_j"], "f", "edge"),
    ("edges", ["node_i", "node_j"], "q", "weakest"),
    ("entry_exit", ["kind", "name"], "share", "entry_exit"),
    ("crossings", ["node_in", "node_out"], "u", "crossing"))

RESULTS = []                           # one row per check; all are V9, the independent recomputation


def record(item, ok, detail=""):
    """One row of check_summary.csv, printed as it is made."""
    RESULTS.append({"check": "V9", "item": item, "passed": bool(ok), "detail": str(detail)})
    print(("ok    " if ok else "FAILED") + f" {item}" + (f"   [{detail}]" if detail else ""))


def over(values, how=np.mean):
    """Mean (or min, max) of the values that exist: a window or a run without a value is left out. NaN if none."""
    kept = [x for x in values if not np.isnan(x)]
    return float(how(kept)) if kept else np.nan


# ---------------------------------------------------------------------------------------------------- inputs

class Inputs:
    """What study.json, nodes.csv and endpoints.csv say: runs and conditions, the residues with their labels, the
    sources and targets with their groups."""

    def __init__(self, config):
        config = Path(config).resolve()
        cfg = json.loads(config.read_text())
        self.folder = (config.parent / cfg.get("inputs", "data/gcpaths_inputs")).resolve()
        self.summary = (config.parent / cfg.get("summary", "results/gcpaths_summary")).resolve()
        self.runs = [str(r["run"]) for r in cfg["runs"]]
        self.runs_of = {}                                                   # condition -> its runs
        for r in cfg["runs"]:
            self.runs_of.setdefault(str(r.get("condition", r["run"])), []).append(str(r["run"]))
        self.conditions = [str(c) for c in cfg.get("conditions") or self.runs_of]
        assert set(self.conditions) == set(self.runs_of), "study.json: conditions and runs disagree"
        self.length_column, self.kbt = (cfg.get("length", {}).get(key) for key in ("column", "kbt"))

        nodes = pd.read_csv(self.folder / "nodes.csv", dtype=str, keep_default_na=False)
        ends = pd.read_csv(self.folder / "endpoints.csv", dtype=str, keep_default_na=False)
        self.n = len(nodes)
        assert nodes.node.astype(int).tolist() == list(range(self.n)), "nodes.csv: number the residues 0 to N-1"
        if cfg.get("labels"):                                               # its labels win over those of nodes.csv
            extra = pd.read_csv((config.parent / cfg["labels"]).resolve(), dtype=str, keep_default_na=False)
            assert extra.node.tolist() == nodes.node.tolist(), "the label table must have the rows of nodes.csv"
            for c in extra.columns.intersection(["chain", "class", "region"]):
                nodes[c] = extra[c]

        def column(*names):                                                 # the first of these columns that exists
            return next((nodes[c].tolist() for c in names if c in nodes.columns), [""] * self.n)
        self.domain, self.module, self.element = nodes.domain.tolist(), column("module"), column("region")

        # sources, targets and target groups; 'all' holds every target
        node, group = ends.node.astype(int), ends.get("group", pd.Series("", index=ends.index))
        self.sources = node[ends.role == "source"].tolist()
        self.targets = node[ends.role == "target"].tolist()
        self.ends = set(self.sources) | set(self.targets)
        self.groups_of = {t: ("all", g) if g else ("all",) for t, g in zip(self.targets, group[ends.role == "target"])}
        self.groups = list(dict.fromkeys(g for t in self.targets for g in self.groups_of[t]))
        self.pairs = {g: len(self.sources) * sum(g in of for of in self.groups_of.values()) for g in self.groups}

        # classes of edges: pairwise from the classes of the residues, then renamed or merged by edge_classes
        cls = column("class", "part", "domain")
        order = [str(c) for c in cfg.get("class_order") or dict.fromkeys(cls)]
        renamed = {old: name for name, olds in cfg.get("edge_classes", {}).items() for old in olds}
        self.cls = [order.index(c) for c in cls]
        self.pair_class = {}                                                # (a, b), a <= b in the order -> class
        for a, x in enumerate(order):
            for b, y in enumerate(order[a:], a):
                name = f"inside {x}" if a == b else f"{x}–{y}"
                self.pair_class[(a, b)] = renamed.get(name, name)
        self.class_columns = {name: "soft_" + re.sub(r"\W+", "_", name).strip("_") for name in self.pair_class.values()}
        self.share_columns = ["share_with_path", "share_h0", "h_mean", "share_c_ge_0.5", *self.class_columns.values()]
        self.length_columns = D_COLUMNS + ["K_" + c for c in D_COLUMNS] * bool(self.kbt)

        # target region: the residues with a module. Sources lie outside it, targets inside
        self.has_region = any(self.module)
        if self.has_region:
            assert not any(self.module[s] for s in self.sources) and all(self.module[t] for t in self.targets), \
                "with a target region (column module) every source must lie outside it and every target inside"
        self.module_groups = cfg.get("module_groups", {})
        self.group_of_module = {m: name for name, members in self.module_groups.items() for m in members}
        outside = list(dict.fromkeys(d for d, m in zip(self.domain, self.module) if not m))   # not wholly inside
        chains = {d: set() for d in outside}
        for d, c in zip(self.domain, column("chain", "segid")):
            if d in chains:
                chains[d].add(c)
        chains = {d: c.pop() if len(c) == 1 else "" for d, c in chains.items()}
        # exit shares per chain are listed if each of these domains lies in one chain and some chain has several
        self.exit_chain = chains if all(chains.values()) and len(set(chains.values())) < len(chains) else {}

        # the rows that regions.csv and entry_exit.csv have for every group, and the tables of this study
        regions = dict.fromkeys((d, e) for d, x in zip(self.domain, self.element) for e in ("", x))
        kinds = [("entry module", m) for m in sorted(set(self.module) - {""})]
        kinds += [("entry module group", name) for name in self.module_groups]
        kinds += [("exit domain", d) for d in outside] + [("exit chain", c) for c in set(self.exit_chain.values())]
        kinds += [(OWN, "")] + [(OWN_GROUP, "")] * bool(self.module_groups) + [(SEVERAL, "")]
        self.expected = {"region": [(g, *k) for g in self.groups for k in regions],
                         "entry_exit": [(g, *k) for g in self.groups for k in kinds]}
        self.tables = ["paths", "routers_runs", "routers_conditions", "end_residues", "regions", "edges"] \
            + ["routers_groups"] * (len(self.groups) > 1) + ["entry_exit", "crossings"] * self.has_region

    def class_of_edge(self, i, j):
        """Class of the edge between two residues."""
        return self.pair_class[tuple(sorted((self.cls[i], self.cls[j])))]

    def lengths(self, run):
        """[window] -> {(i, j): length} with i < j: the raw length column that study.json names, otherwise -ln gc."""
        e = pd.read_parquet(self.folder / run / "edges.parquet")
        value = e[self.length_column] if self.length_column else -np.log(e.gc.to_numpy(dtype=float))
        out = [{} for _ in range(int(e.window.max()) + 1)]
        for w, i, j, x in zip(e.window.tolist(), e.node_i.tolist(), e.node_j.tolist(), value.tolist()):
            out[w][(min(i, j), max(i, j))] = x
        return out


# ---------------------------------------------------------------------------------------------------- paths

def optimal_paths(length, inp):
    """The optimal paths of one window with NetworkX: {(s, t): (length, path, hop distance)} for every pair with a
    path, and the number of these pairs that have a second optimal path."""
    G = nx.Graph()
    G.add_nodes_from(range(inp.n))
    G.add_weighted_edges_from((i, j, x) for (i, j), x in length.items())
    found, dist = {}, {}
    for s in inp.sources:
        dist[s], path = nx.single_source_dijkstra(G, s)                    # Dijkstra on the edge lengths
        hops = nx.single_source_shortest_path_length(G, s)                 # breadth-first search
        found.update({(s, t): (dist[s][t], path[t], hops[t]) for t in inp.targets if t in path})
    ij = np.array(list(length), dtype=int).reshape(-1, 2)
    i, j, x = ij[:, 0], ij[:, 1], np.array(list(length.values()), dtype=float)
    tol = TIE * max([1.0] + [d for d, _, _ in found.values()])
    second = 0
    for s in inp.sources:
        d = np.full(inp.n, np.inf)
        d[list(dist[s])] = list(dist[s].values())
        with np.errstate(invalid="ignore"):                                 # inf - inf where s reaches neither end
            head = np.concatenate([j[np.abs(d[i] + x - d[j]) <= tol], i[np.abs(d[j] + x - d[i]) <= tol]])
        forked = set(np.flatnonzero(np.bincount(head, minlength=inp.n) > 1).tolist())   # reached over two edges
        second += sum(not forked.isdisjoint(found[s, t][1]) for t in inp.targets if (s, t) in found)
    return found, second


def entry_and_exit(path, inp):
    """First crossing of a path into the target region, (residue inside, residue outside), and the rows of
    entry_exit.csv that its pair counts for, [(kind, name)]."""
    j = next(k for k, v in enumerate(path) if inp.module[v])               # the first step that ends inside
    inside, outside, target = path[j], path[j - 1], path[-1]
    module, own, domain = inp.module[inside], inp.module[target], inp.domain[outside]
    kinds = [("entry module", module), ("exit domain", domain)]
    kinds += [("entry module group", name) for name, members in inp.module_groups.items() if module in members]
    if domain in inp.exit_chain:
        kinds.append(("exit chain", inp.exit_chain[domain]))
    if module == own:
        kinds.append((OWN, ""))
    if inp.module_groups and inp.group_of_module.get(module, module) == inp.group_of_module.get(own, own):
        kinds.append((OWN_GROUP, ""))                                       # a module in no group stands for itself
    if sum(bool(inp.module[a]) != bool(inp.module[b]) for a, b in zip(path, path[1:])) > 1:
        kinds.append((SEVERAL, ""))
    return (inside, outside), kinds


def tally_window(length, found, inp):
    """{group: counts} over the pairs with a path of one window, for all targets and for every target group.

    Per pair: length d, steps n, hop distance, c = weakest step / d. Number of pairs per class of the weakest step,
    residue between the ends, region, edge, weakest step, first crossing and row of entry_exit.csv. 'end' (all
    targets only): the pairs that have the residue as their source or target."""
    names = ("class", "inner", "region", "edge", "weakest", "crossing", "entry_exit", "end")
    tally = {g: {"d": [], "n": [], "hops": [], "c": [], "ties": 0, **{x: Counter() for x in names}} for g in inp.groups}
    for (s, t), (d, path, hops) in found.items():
        steps = [(a, b) if a < b else (b, a) for a, b in zip(path, path[1:])]
        size = [length[e] for e in steps]
        m = max(size)
        weakest = steps[size.index(m)]                                      # the first of the largest steps
        inner = [(v,) for v in path[1:-1]]
        regions = {(inp.domain[v], e) for (v,) in inner for e in ("", inp.element[v])}    # each counts once per path
        crossing, kinds = entry_and_exit(path, inp) if inp.has_region else (None, [])
        for g in inp.groups_of[t]:
            a = tally[g]
            for key, value in (("d", d), ("n", len(steps)), ("hops", hops), ("c", m / d)):
                a[key].append(value)
            a["ties"] += sum(x >= m * (1 - SAME) for x in size) > 1
            a["class"][inp.class_of_edge(*weakest)] += 1
            a["weakest"][weakest] += 1
            a["inner"].update(inner)
            a["region"].update(regions)
            a["edge"].update(steps)
            a["entry_exit"].update(kinds)
            if crossing:
                a["crossing"][crossing] += 1
        tally["all"]["end"].update((s, t))
    return tally


# ---------------------------------------------------------------------------------------------------- quantities

def pair_statistics(tallies):
    """The columns of paths.csv that are taken over the pairs of one or several windows together."""
    d, n, hops, c = (np.array([x for a in tallies for x in a[key]], dtype=float) for key in ("d", "n", "hops", "c"))
    if len(d) == 0:
        return {}
    row = {"d_min": d.min(), "d_max": d.max(), "n_median": np.median(n), "n_max": n.max(),
           "n_min_median": np.median(hops), "c_median": np.median(c), "soft_ties": sum(a["ties"] for a in tallies)}
    row.update({name: np.quantile(d, q) for name, q in D_QUANTILES.items()})
    return row


def window_shares(a, total, inp):
    """The columns of paths.csv that are counted in one window and then averaged over windows and runs."""
    pairs = len(a["d"])
    row = {"share_with_path": pairs / total}
    if pairs:
        extra = np.array(a["n"]) - np.array(a["hops"])                      # h = n - n_min
        row.update({"share_h0": np.mean(extra == 0), "h_mean": extra.mean(),
                    "share_c_ge_0.5": np.mean(np.array(a["c"]) >= 0.5)})
        row.update({column: a["class"][name] / pairs for name, column in inp.class_columns.items()})
    return row


def level_row(tallies, parts, g, inp):
    """A row of paths.csv for group g: the pairs of the windows `tallies` together, and for the shares the mean of
    `parts` (the window itself, the windows of a run, the runs of a condition) without those that have no value."""
    medians = [float(np.median(a["d"])) for a in tallies if a["d"]]
    row = {"pairs": inp.pairs[g] * len(tallies), "pairs_with_path": sum(len(a["d"]) for a in tallies),
           **pair_statistics(tallies), "d_window_median_min": min(medians, default=np.nan),
           "d_window_median_max": max(medians, default=np.nan)}
    if inp.kbt:                                                             # stiffness of a path: kbt / its length
        row.update({"K_" + c: inp.kbt / x for c, x in row.items() if c.startswith("d_")})
    row.update({c: over([p.get(c, np.nan) for p in parts]) for c in inp.share_columns})
    return row


def run_shares(windows, name, inp):
    """{group: {key: share}} of one run for the counts `name`: count / pairs with a path in every window in which the
    group has such pairs, then the mean over these windows. None for a group without a pair with a path."""
    out = {}
    for g in inp.groups:
        used = [tally[g] for tally in windows if tally[g]["d"]]
        out[g] = Counter() if used else None
        for a in used:
            for key, count in a[name].items():
                out[g][key] += count / len(a["d"]) / len(used)
    return out


def router_shares(windows, inp):
    """Router shares of one run as {column: {(residue,): value}}, with the columns B_w<k> (window k) and B (the mean
    over all windows of the run): first of the residues that are no ends, then of the sources and targets.
    B_w(v) = pairs with v between the ends of their path / pairs with a path that do not end at v."""
    columns = ["B"] + [f"B_w{w}" for w in range(len(windows))]
    routers, ends = ({c: Counter() for c in columns} for _ in range(2))
    for w, tally in enumerate(windows):
        a = tally["all"]
        for (v,), count in a["inner"].items():
            share = count / (len(a["d"]) - a["end"][v])
            out = ends if v in inp.ends else routers
            out[f"B_w{w}"][(v,)] = share
            out["B"][(v,)] += share / len(windows)
    return routers, ends


def level_values(shares, listed):
    """{key: [value in every run]} for the keys (group, ...) listed and for those with a share in some run. The
    value of a run is its share, 0 where the key lies on no path of the run, and NaN where the group has no pair with
    a path in the run (for the columns B_w<k>: where the run has no such window)."""
    keys = set(listed) | {(g, *k) for s in shares for g, d in s.items() if d for k in d}
    return {key: [np.nan if s.get(key[0]) is None else s[key[0]].get(key[1:], 0.0) for s in shares] for key in keys}


# ---------------------------------------------------------------------------------------------------- comparison

def read_table(folder, name):
    """A summary table with every cell as text (a label may look like a number); node and window numbers as integers,
    window -1 in the rows of a run or condition."""
    path = folder / f"{name}.csv"
    if not path.is_file():
        raise SystemExit(f"{path}: this table of summarize.py is missing")
    t = pd.read_csv(path, dtype=str, keep_default_na=False)
    for c in t.columns.intersection(["node", "node_i", "node_j", "node_in", "node_out"]):
        t[c] = t[c].astype(int)
    if "window" in t.columns:
        t["window"] = [int(float(w)) if w else -1 for w in t.window]
    return t


def rows_of(t, level, name):
    """The rows of a table that belong to one run or to one condition (level: 'run' or 'condition')."""
    keep = t[level] == name
    return t[keep & (t.level == level)] if "level" in t.columns else t[keep]


def cells(t, keys, column):
    """{key: value} of one column of a table; keys: the columns that identify a row. An empty cell is NaN."""
    out = dict(zip(zip(*(t[k].tolist() for k in keys)), pd.to_numeric(t[column]).tolist()))
    assert len(out) == len(t), f"several rows with the same {keys}"
    return out


def compare(item, mine, table, relative=False):
    """Record one check: the values of this script against those of a table, both {key: value}.

    Both must have the same keys; where one has no value (NaN, an empty cell) the other must have none; all other
    values must agree within ABS, or within REL of the value of the table if relative is set."""
    wrong, worst = list(set(mine) ^ set(table)), 0.0                        # first the keys that one side lacks
    for key in set(mine) & set(table):
        a, b = float(mine[key]), float(table[key])
        if a != a or b != b:                                                # NaN: no value
            if a == a or b == b:
                wrong.append(key)
            continue
        diff = abs(a - b) / abs(b) if relative and b else abs(a - b)
        worst = max(worst, diff)
        if diff > (REL if relative else ABS):
            wrong.append(key)
    detail = f"{len(set(mine) | set(table))} values, largest difference {worst:.2e}"
    if wrong:
        key = min(wrong, key=str)
        detail += f"; {len(wrong)} differ, for example {key}: {mine.get(key, 'no value')} here, " \
                  f"{table.get(key, 'no row')} in the table"
    record(item, not wrong, detail)


def compare_rows(item, rows, t, keys, columns, relative=False):
    """Columns of paths.csv: the rows {key: {column: value}} of this script against the rows t of the table."""
    mine = {(*key, c): row.get(c, np.nan) for key, row in rows.items() for c in columns}
    table = {(*key, c): x for c in columns if c in t.columns for key, x in cells(t, keys, c).items()}
    compare(item, mine, table, relative)


def compare_table(item, t, keys, columns, shares, expected=None):
    """Columns of a table with one row per group and key against the shares of this script.

    t: the rows of one run or of one condition; keys: the columns that identify a row, the group first;
    columns: {column: how}, how being the mean, the smallest or the largest over the runs; shares: one
    {group: {key: share}} per run (one run: its own value); expected: the rows that the table must have, for a table
    that lists more than what lies on a path."""
    table = {(*k, c): x for c in columns for k, x in cells(t, keys, c).items()}
    values = level_values(shares, {k[:-1] for k in table} if expected is None else expected)
    compare(item, {(*k, c): over(v, how) for k, v in values.items() for c, how in columns.items()}, table)


def check_tables(label, level, name, shares, inp, T):
    """The tables with one row per residue, region, edge or kind of entry: the rows of one run (shares: its own, as a
    list of one) or of one condition (shares: those of its runs)."""
    spread = {"_run_min": min, "_run_max": max} if level == "condition" else {}
    for table, keys, column, counts in SHARE_TABLES:
        if table in T:                                                      # not without target groups or region
            t = rows_of(T[table], level, name)
            how = {column: np.mean, **{column + end: f for end, f in spread.items() if column + end in t.columns}}
            compare_table(f"{label}: {table}.csv, {column}", t, ["group"] + keys, how, [s[counts] for s in shares],
                          inp.expected.get(counts))
    routers = "routers_runs" if level == "run" else "routers_conditions"
    for table, counts in ((routers, "B"), ("end_residues", "B_end")):       # the column takes the place of the group
        t = rows_of(T[table], level, name)
        if level == "run":                                                  # one row per residue and column B, B_w<k>
            t = t.melt(id_vars="node", value_vars=[c for c in t.columns if re.fullmatch(r"B(_w\d+)?", c)],
                       var_name="column", value_name="value")
            compare_table(f"{label}: {table}.csv, B of the run and of its windows", t, ["column", "node"],
                          {"value": np.mean}, [s[counts] for s in shares])
        else:
            compare_table(f"{label}: {table}.csv, B", t.assign(column="B"), ["column", "node"],
                          {"B": np.mean, "B_run_min": min, "B_run_max": max}, [{"B": s[counts]["B"]} for s in shares])


def check_run(run, inp, T):
    """One run: its paths computed again and its rows of every table compared. Returns what its condition needs."""
    lengths = inp.lengths(run)
    windows, pairs, second = [], 0, 0
    for length in lengths:
        found, n = optimal_paths(length, inp)
        windows.append(tally_window(length, found, inp))
        pairs, second = pairs + len(found), second + n
    record(f"{run}: one optimal path for every pair with a path", second == 0,
           f"{pairs} pairs with a path in {len(windows)} windows, {second} of them with a second optimal path")

    rows = {}                                                               # (level, window, group) -> row of paths.csv
    for g in inp.groups:
        tallies = [tally[g] for tally in windows]
        parts = [window_shares(a, inp.pairs[g], inp) for a in tallies]
        rows.update({("window", w, g): level_row([a], [p], g, inp) for w, (a, p) in enumerate(zip(tallies, parts))})
        rows[("run", -1, g)] = level_row(tallies, parts, g, inp)
    t = T["paths"][T["paths"].run == run]
    compare_rows(f"{run}: paths.csv, window and run rows, pairs, shares, steps and weakest step", rows, t,
                 ["level", "window", "group"], PAIR_COLUMNS + inp.share_columns)
    compare_rows(f"{run}: paths.csv, window and run rows, path lengths", rows, t, ["level", "window", "group"],
                 inp.length_columns, relative=True)

    names = ("inner", "region", "edge", "weakest", "entry_exit", "crossing")
    shares = {name: run_shares(windows, name, inp) for name in names}
    shares["b"] = {g: None if d is None else {k: x for k, x in d.items() if k[0] not in inp.ends}
                   for g, d in shares.pop("inner").items() if g != "all"}   # target groups, residues that are no ends
    shares["B"], shares["B_end"] = router_shares(windows, inp)
    check_tables(run, "run", run, [shares], inp, T)

    t = rows_of(T["edges"], "run", run)
    table = {(*k, c): x for c in t.columns if re.fullmatch(r"len_w\d+", c)
             for k, x in cells(t, ["node_i", "node_j", "group"], c).items()}
    mine = {(i, j, g, c): lengths[int(c[5:])].get((i, j), np.nan) if int(c[5:]) < len(lengths) else np.nan
            for i, j, g, c in table}
    compare(f"{run}: edges.csv, length of every edge in every window", mine, table, relative=True)
    return {"windows": windows, "rows": rows, "shares": shares}


def check_condition(cond, runs, inp, T):
    """The rows of one condition from its runs, all of which were computed again."""
    rows = {}
    for g in inp.groups:
        parts = [r["rows"][("run", -1, g)] for r in runs]
        row = level_row([tally[g] for r in runs for tally in r["windows"]], parts, g, inp)
        for c in inp.share_columns:
            values = [p[c] for p in parts]
            row[c + "_run_min"], row[c + "_run_max"] = over(values, min), over(values, max)
        rows[(g,)] = row
    t = rows_of(T["paths"], "condition", cond)
    spread = [c + end for c in inp.share_columns for end in ("_run_min", "_run_max")]
    compare_rows(f"condition {cond}: paths.csv, pairs, shares, steps and weakest step", rows, t, ["group"],
                 PAIR_COLUMNS + inp.share_columns + spread)
    compare_rows(f"condition {cond}: paths.csv, path lengths", rows, t, ["group"], inp.length_columns, relative=True)
    check_tables(f"condition {cond}", "condition", cond, [r["shares"] for r in runs], inp, T)


def check_classes(inp, T):
    """The class of every edge of edges.csv and crossings.csv, from the classes of its two residues."""
    for name, a, b in (("edges", "node_i", "node_j"), ("crossings", "node_in", "node_out")):
        if name in T:
            t = T[name]
            wrong = sum(inp.class_of_edge(i, j) != c for i, j, c in zip(t[a], t[b], t["class"]))
            record(f"{name}.csv: class of every edge", wrong == 0, f"{len(t)} rows, {wrong} with another class")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", default="study.json", help="the study file (default: study.json in this folder)")
    ap.add_argument("--runs", nargs="+", help="runs to compute again (default: every run of the study file)")
    ap.add_argument("--summary", type=Path, help="folder of the summary tables (default: that of the study file)")
    args = ap.parse_args()
    inp = Inputs(args.config)
    runs = list(dict.fromkeys(args.runs or inp.runs))
    if set(runs) - set(inp.runs):
        ap.error(f"not a run of {args.config}: {', '.join(sorted(set(runs) - set(inp.runs)))}")
    summary = args.summary.resolve() if args.summary else inp.summary
    T = {name: read_table(summary, name) for name in inp.tables}

    done = {run: check_run(run, inp, T) for run in runs}
    for cond in inp.conditions:
        if all(run in done for run in inp.runs_of[cond]):
            check_condition(cond, [done[run] for run in inp.runs_of[cond]], inp, T)
    check_classes(inp, T)

    out = summary / "check_summary.csv"
    pd.DataFrame(RESULTS, columns=["check", "item", "passed", "detail"]).to_csv(out, index=False)
    failed = sum(not r["passed"] for r in RESULTS)
    print(f"{len(RESULTS) - failed} passed, {failed} failed -> {out}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
