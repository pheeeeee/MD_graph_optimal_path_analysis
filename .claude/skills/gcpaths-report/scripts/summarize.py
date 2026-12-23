#!/usr/bin/env python
"""Summary tables of a gcpaths study: per window, per run and per condition, for any system.

    python summarize.py [--config study.json] [--overwrite]

Everything that is specific to a study comes from three places, and from nowhere else:

  study.json                 the runs with their conditions, and a few settings (see below)
  <inputs>/nodes.csv         one row per residue: node, domain, and the labels the tables print
  <inputs>/endpoints.csv     the sources and the targets, with a group for every target or for none

Reads, for every run of study.json:
  <inputs>/<run>/edges.parquet      window, node_i, node_j, gc [, the raw length]
  <results>/<run>/                  the ten output folders of the package (scripts/run_all.sh)
Writes, under <summary>/:
  paths.csv               pairs with a path, length, steps, extra steps, the weakest step and its class
  pairs.csv               one row per pair with a path and window: d, n, n_min, h, m, c, class of the weakest
                          step, route (the table that paths.csv is counted from)
  routers_runs.csv        every residue on a path, per run: router share, rank, hop graph, shuffle tests, removal
  routers_conditions.csv  the same per condition, with the smallest and the largest run
  routers_top.csv         the residues in the router set of some condition, with every condition side by side
  routers_groups.csv      router share among the paths to each target group
  end_residues.csv        sources and targets on the paths of other pairs
  regions.csv             share of the paths through each domain and each named region
  edges.csv, edges_summary.csv, crossings.csv     share of the paths along each edge; first crossings
  entry_exit.csv          entry module and exit domain                      (only with a target region)
  routes.csv, occupancy.csv                       domain routes and domain occupancy
  condition_changes.csv   residues whose share differs from the reference condition (only with one)
  hop_comparison.csv      weighted length against the hop graph: routers in common, correlation, concentration
  other_comparison.csv    the same against router shares of another weight   (only with such a table)
  shuffle_pairs.csv       path lengths against the shuffled graphs
  knockout.csv            removal of every residue on a path
  numbers.csv, checks.csv, manifest.json

No path is computed here: the script counts and averages what the package wrote, and checks its own counts
against the package's tables (checks V1 to V8 and V11 of references/summary-tables.md). It stops at the first
failed check. check_summary.py computes the paths again from the edge tables and compares.

study.json (paths are relative to the folder of the file; only "runs" is required):
  "inputs", "results", "summary"   folders; defaults data/gcpaths_inputs, results/gcpaths, results/gcpaths_summary
  "runs"                 [{"run": folder name, "condition": name, "label": name to print}, ...]
  "conditions"           the conditions in the order of the tables (default: order of first appearance)
  "reference_condition"  the condition the others are compared with; needs two or more runs
  "condition_values"     {condition: number} if the conditions are ordered (a force, a concentration)
  "length"               {"column": raw length column of the edge tables (default: -ln gc is used),
                          "unit": unit of the length, "kbt": k_B T in units of stiffness x length, if the length is a
                          variance, so that kbt / length is a stiffness, "stiffness_unit": its unit}
  "class_order"          order of the node classes (column `class` of nodes.csv, else `part`) in the edge classes
  "edge_classes"         {name: [classes]} to rename or merge classes of edges. Without it an edge is "inside X"
                         if both residues have the node class X, and "X–Y" otherwise (X before Y in class_order)
  "module_groups"        {name: [modules]} for entry shares of several modules together
  "windows"              a table run, window [, t_first_ns, t_last_ns, frames] to print with every window
  "other_routers"        {"file": table run, node, share; "label": name} router shares of another weight
  "top"                  size of a router set (default 20, the rank the router ranking was run with)
  "min_change"           smallest difference of a share that counts as a change (default 0.10)

  "labels"               a table node, [node_id, chain, class, region, region_source] with one row per residue

Columns of nodes.csv that the tables use: node, domain; optional segid, resid, resname, chain, node_id, module
(target region), class (classes of edges; default: part), region (named region of the residue, empty where none),
region_source (where the name comes from). The last five can also stand in the table "labels", which wins over
nodes.csv. Put them there: the package records the hash of nodes.csv in every manifest, so nodes.csv must not change
once the runs are made, while a region name is often added or corrected later.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import re
import sys
import warnings
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import spearmanr

FOLDERS = ["paths", "paths_hop", "betweenness", "betweenness_hop", "shuffle", "shuffle_stratified", "knockout",
           "routes", "routers", "routers_hop"]
EPS = 1e-12
# TIES: shares that are equal as fractions can differ in the last bit as floating-point means. Ranks treat values
# within EPS as equal, and rank correlations are taken on shares rounded to 12 decimals, so that such a difference
# never decides an order.
QUANTILES = {"q05": 0.05, "q25": 0.25, "median": 0.5, "q75": 0.75, "q95": 0.95}
P_LEVEL = 0.05
SEP = " > "                                                                # route separator of the package
LABEL_COLS = ["node", "node_id", "residue", "resname", "resid", "chain", "domain", "region", "role"]
LABEL_ONLY = ["node_id", "chain", "class", "region", "region_source"]          # columns a label table may hold
LEVELS = {"window": 0, "run": 1, "condition": 2}

READ: list[Path] = []                                                      # every file read, for the manifest
CHECKS: list[dict] = []
S = None                                                                   # the study (set in main)
N = 0                                                                      # number of residues


def slug(name):
    """A label as part of a column name: 'inside V' -> 'inside_V', '5 mM' -> '5_mM'."""
    return re.sub(r"\W+", "_", str(name)).strip("_")


class Study:
    """The configuration of study.json."""

    def __init__(self, path):
        path = Path(path).resolve()
        cfg = json.loads(path.read_text())
        self.path, self.root, self.cfg = path, path.parent, cfg
        folder = lambda key, default: (self.root / cfg.get(key, default)).resolve()                     # noqa: E731
        self.inputs = folder("inputs", "data/gcpaths_inputs")
        self.results = folder("results", "results/gcpaths")
        self.out = folder("summary", "results/gcpaths_summary")
        runs = cfg["runs"]
        self.runs = [r["run"] for r in runs]
        assert len(set(self.runs)) == len(self.runs) and self.runs, "study.json: the runs must be named, each once"
        self.cond_of = {r["run"]: str(r.get("condition", r["run"])) for r in runs}
        self.label_of = {r["run"]: str(r.get("label", r["run"])) for r in runs}
        self.conds = [str(c) for c in cfg.get("conditions") or dict.fromkeys(self.cond_of.values())]
        assert sorted(self.conds) == sorted(set(self.cond_of.values())), "study.json: conditions and runs disagree"
        self.cond_runs = {c: [i for i, r in enumerate(self.runs) if self.cond_of[r] == c] for c in self.conds}
        self.reference = cfg.get("reference_condition")
        assert self.reference is None or self.reference in self.conds, "study.json: unknown reference_condition"
        self.cond_values = cfg.get("condition_values")
        length = cfg.get("length", {})
        self.len_col, self.kbt = length.get("column"), length.get("kbt")
        self.class_order = cfg.get("class_order")
        self.edge_classes = cfg.get("edge_classes", {})
        self.module_groups = cfg.get("module_groups", {})
        self.windows = (self.root / cfg["windows"]).resolve() if cfg.get("windows") else None
        self.labels = (self.root / cfg["labels"]).resolve() if cfg.get("labels") else None
        self.other = cfg.get("other_routers")
        self.top, self.min_change = int(cfg.get("top", 20)), float(cfg.get("min_change", 0.10))


def sha256(path, chunk=1 << 24):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while block := f.read(chunk):
            h.update(block)
    return h.hexdigest()


def rel(path):
    """Path below the study folder, or the path itself for a file elsewhere."""
    path = Path(path).resolve()
    return str(path.relative_to(S.root)) if S.root in path.parents else str(path)


def source(path):
    """Register a file that is read. Only the runs of study.json are read (V1)."""
    path = Path(path)
    READ.append(path)
    return path


def write_checks():
    S.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(CHECKS, columns=["check", "item", "passed", "detail"]).to_csv(S.out / "checks.csv", index=False)


def check(name, item, ok, detail=""):
    """Record a check; at the first failure write checks.csv and stop."""
    CHECKS.append({"check": name, "item": item, "passed": bool(ok), "detail": str(detail)})
    if not ok:
        write_checks()
        raise SystemExit(f"check failed: {name}: {item}: {detail}")


def close(a, b, tol=EPS):
    """Largest absolute difference of two arrays is at most tol; NaN must sit at the same places."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return a.shape == b.shape and np.array_equal(np.isnan(a), np.isnan(b)) and \
        (np.nanmax(np.abs(a - b), initial=0.0) <= tol)


def maxdiff(a, b):
    return float(np.nanmax(np.abs(np.asarray(a, dtype=float) - np.asarray(b, dtype=float)), initial=0.0))


def wmean(x):
    """Mean over the windows of a run (axis 0). A window without a value (a group without a pair) is left out."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanmean(np.asarray(x, dtype=float), axis=0)


def ratio(count, n):
    """count / n along the first two axes [window, group]; NaN where the group has no pair in the window."""
    n = np.asarray(n, dtype=float)
    n = n.reshape(n.shape + (1,) * (np.ndim(count) - n.ndim))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, np.asarray(count, dtype=float) / n, np.nan)


# ---------------------------------------------------------------------------------------------------- labels

class Labels:
    """The residues with their labels, the target groups, the classes of edges and the regions."""

    def __init__(self):
        global N
        nodes = pd.read_csv(source(S.inputs / "nodes.csv"), keep_default_na=False, dtype=str)
        ends = pd.read_csv(source(S.inputs / "endpoints.csv"), keep_default_na=False, dtype=str)
        N = len(nodes)
        if S.labels is not None:                                            # labels that the package does not read
            extra = pd.read_csv(source(S.labels), keep_default_na=False, dtype=str)
            cols = [c for c in extra.columns if c in LABEL_ONLY]     # other columns (groupings to try) are not used
            read_by_package = sorted(set(extra.columns) & {"part", "domain", "module"})
            check("V1 inputs", "the label table has one row per residue, in the order of nodes.csv, and none of the "
                  "columns that the package reads from nodes.csv (part, domain, module)",
                  "node" in extra.columns and extra.node.tolist() == nodes.node.tolist() and not read_by_package,
                  read_by_package)
            for c in cols:
                nodes[c] = extra[c].to_numpy()
        col = lambda name, default: nodes[name] if name in nodes.columns else default                   # noqa: E731
        check("V1 inputs", "nodes.csv numbers the residues 0 to N-1 and gives every one a domain",
              "node" in nodes.columns and np.array_equal(nodes.node.astype(int).to_numpy(), np.arange(N))
              and "domain" in nodes.columns and (nodes.domain != "").all())
        blank = pd.Series([""] * N)
        segid, resname = col("segid", blank), col("resname", blank)
        resid = col("resid", nodes.node).astype(str)
        if resid.str.fullmatch(r"-?\d+").all():                             # 100A and the like stay text
            resid = resid.astype(int)
        t = pd.DataFrame({"node": np.arange(N), "resname": resname.to_numpy(), "resid": resid.to_numpy(),
                          "chain": col("chain", segid).to_numpy(), "domain": nodes.domain.to_numpy(),
                          "region": col("region", blank).to_numpy()})
        t.insert(1, "node_id", col("node_id", segid + ":" + resid.astype(str) if "segid" in nodes.columns
                                   else nodes.node).to_numpy())
        ends["node"] = ends.node.astype(int)
        if "group" not in ends.columns:
            ends["group"] = ""
        t["role"] = "other"
        t.loc[ends.node[ends.role == "source"].to_numpy(), "role"] = "source"
        t.loc[ends.node[ends.role == "target"].to_numpy(), "role"] = "target"
        tg = ends[ends.role == "target"]
        check("V1 inputs", "endpoints.csv: sources and targets, no residue twice, a group for every target or for none",
              set(ends.role) == {"source", "target"} and not ends.node.duplicated().any()
              and ((tg.group != "").all() or (tg.group == "").all()) and "all" not in set(tg.group))
        t["target_group"] = ""
        t.loc[tg.node.to_numpy(), "target_group"] = tg.group.to_numpy()
        t["residue"] = [(f"{d} {rn.capitalize()}{ri}" if rn else f"{d} {ri}") + (f" ({e})" if e else "")
                        for d, rn, ri, e in zip(t.domain, t.resname, t.resid, t.region)]
        self.table = t
        self.groups = ["all"] + [g for g in dict.fromkeys(tg.group) if g]
        self.group = np.array([self.groups.index(g) if g else 0 for g in t.target_group])     # 0, or 1.. for a target
        self.end = (t.role != "other").to_numpy()
        self.sources = np.flatnonzero((t.role == "source").to_numpy())
        self.targets = np.flatnonzero((t.role == "target").to_numpy())
        self.pairs_of = {g: len(self.sources) * (len(self.targets) if g == "all" else int((t.target_group == g).sum()))
                         for g in self.groups}

        self.domains = list(dict.fromkeys(t.domain))
        self.domain = t.domain.to_numpy()
        self.dom = np.array([self.domains.index(d) for d in t.domain])
        module = col("module", blank).to_numpy()
        self.in_region = module != ""
        self.has_region = bool(self.in_region.any())
        self.modules = sorted(set(module[self.in_region].tolist()))          # the order of the package
        self.mod = np.array([self.modules.index(m) if m else -1 for m in module])
        self.module = module
        if self.has_region:
            check("V1 inputs", "with a target region (column module): every source outside it, every target inside",
                  not self.in_region[self.sources].any() and self.in_region[self.targets].all())
            for name, members in S.module_groups.items():
                check("V1 inputs", f"module group {name}: its modules exist", set(members) <= set(self.modules), members)

        cls = col("class", col("part", nodes.domain)).to_numpy()             # class, else part, else domain
        order = [str(c) for c in (S.class_order or dict.fromkeys(cls))]
        check("V1 inputs", "every residue has a class for the classes of edges",
              set(cls) <= set(order) and "" not in set(cls), sorted(set(cls) - set(order)))
        self.cls = np.array([order.index(c) for c in cls])
        pairs = [f"inside {order[a]}" if a == b else f"{order[a]}–{order[b]}"
                 for a in range(len(order)) for b in range(a, len(order))]
        merged = {member: name for name, members in S.edge_classes.items() for member in members}
        check("V1 inputs", "edge_classes of study.json names classes of edges that exist", set(merged) <= set(pairs),
              sorted(set(merged) - set(pairs)))
        self.class_names, self.class_index, k = [], {}, 0
        for a in range(len(order)):
            for b in range(a, len(order)):
                name = merged.get(pairs[k], pairs[k])
                if name not in self.class_names:
                    self.class_names.append(name)
                self.class_index[(a, b)] = self.class_names.index(name)
                k += 1
        self.soft_cols = ["soft_" + slug(c) for c in self.class_names]

        regions = [{"region": d, "kind": "domain", "domain": d, "element": "", "member": self.domain == d}
                   for d in self.domains]
        named = t[t.region != ""].groupby(["domain", "region"], sort=False).node.min()
        for (d, e), _ in sorted(named.items(), key=lambda kv: (self.domains.index(kv[0][0]), kv[1])):   # sequence order
            regions.append({"region": f"{d} {e}", "kind": "named region", "domain": d, "element": e,
                            "member": ((t.domain == d) & (t.region == e)).to_numpy()})
        self.regions = pd.DataFrame([{k: v for k, v in r.items() if k != "member"} for r in regions])
        self.regions["n_residues"] = [int(r["member"].sum()) for r in regions]
        self.member = np.array([r["member"] for r in regions])              # [region, node]

    def cols(self, nodes):
        """Label columns of the given nodes."""
        return self.table.loc[np.asarray(nodes), LABEL_COLS].reset_index(drop=True)

    def edge_class(self, i, j):
        a, b = sorted((int(self.cls[i]), int(self.cls[j])))
        return self.class_index[(a, b)]


def window_times():
    """Optional columns of every window (times, frames) from the table named in study.json."""
    if S.windows is None:
        return None
    t = pd.read_csv(source(S.windows))
    check("V1 inputs", "the window table has the columns run and window", {"run", "window"} <= set(t.columns))
    return t.set_index(["run", "window"])


# ---------------------------------------------------------------------------------------------------- counting

def count_window(lab, pw, n_min, length_of):
    """Counts of one window from its stored optimal paths.

    pw: the pairs with a path (rows of optimal_paths.parquet); n_min: their hop distances;
    length_of: {(i, j): length} of the edges of the window, i < j. Group index 0 is 'all', 1.. the target groups.
    """
    G = len(lab.groups)
    c = {"pairs": np.zeros(G), "inter": np.zeros((G, N)), "region": np.zeros((G, len(lab.member))),
         "entry": np.zeros((G, len(lab.modules))), "exit": np.zeros((G, len(lab.domains))), "multi": np.zeros(G),
         "own": np.zeros(G), "own_group": np.zeros(G), "occ": np.zeros((G, len(lab.domains))), "at_end": np.zeros(N),
         "edge": [Counter() for _ in range(G)], "soft": [Counter() for _ in range(G)],
         "cross": [Counter() for _ in range(G)], "route": [Counter() for _ in range(G)]}
    group_of_module = {m: name for name, members in S.module_groups.items() for m in members}
    rows, bad = [], Counter()
    for s, t, length, n_steps, min_gc, path, nm in zip(pw.source, pw.target, pw.length, pw.n_steps, pw.min_gc,
                                                        pw.path, n_min):
        path = [int(v) for v in path]
        steps = [(a, b) if a < b else (b, a) for a, b in zip(path[:-1], path[1:])]
        if path[0] != s or path[-1] != t or len(steps) != n_steps or len(set(path)) != len(path) \
                or any(e not in length_of for e in steps):
            bad["not a path of the window from the source to the target"] += 1
            continue
        lens = np.array([length_of[e] for e in steps])
        m, k = float(lens.max()), int(np.argmax(lens))                      # weakest step: the first of the largest
        bad["summed length differs from the length of the package"] += abs(lens.sum() - length) > 1e-9 * length
        bad["largest length differs from -ln(min_gc)"] += abs(m + np.log(min_gc)) > 1e-9 * m
        dom = lab.dom[path]
        route = SEP.join(lab.domains[d] for i, d in enumerate(dom) if i == 0 or d != dom[i - 1])
        g = int(lab.group[t])
        if lab.has_region:
            inside = lab.in_region[path]
            j = int(np.argmax(inside))                                      # first residue in the target region
            cross = sum(bool(a) != bool(b) for a, b in zip(inside[:-1], inside[1:]))
            entry_module = lab.module[path[j]]
            own = entry_module == lab.module[t]
            own_group = group_of_module.get(entry_module, entry_module) == group_of_module.get(lab.module[t], lab.module[t])
        for gi in dict.fromkeys((0, g)):
            c["pairs"][gi] += 1
            c["inter"][gi, path[1:-1]] += 1
            c["region"][gi] += lab.member[:, path[1:-1]].any(axis=1)
            c["occ"][gi] += np.bincount(dom, minlength=len(lab.domains))
            c["edge"][gi].update(steps)
            c["soft"][gi][steps[k]] += 1
            c["route"][gi][route] += 1
            if lab.has_region:
                c["entry"][gi, lab.mod[path[j]]] += 1
                c["exit"][gi, dom[j - 1]] += 1
                c["multi"][gi] += cross > 1
                c["own"][gi] += own
                c["own_group"][gi] += own_group
                c["cross"][gi][steps[j - 1]] += 1
        c["at_end"][s] += 1
        c["at_end"][t] += 1
        rows.append((s, t, lab.groups[g], length, n_steps, nm, n_steps - nm, m, m / length,
                     lab.edge_class(*steps[k]), int((lens >= m * (1 - EPS)).sum() > 1), route))
    cols = ["source", "target", "group", "d", "n", "n_min", "h", "m", "c", "soft_class", "tie", "route"]
    return c, pd.DataFrame(rows, columns=cols), bad


def second_route(lab, frac, K):
    """Edge and region counts of one run counted from path_fractions.parquet (V8): the residues of every path
    ordered by their distance from the source. Returns {(window, group index, i, j): n}, [window, group, region]."""
    f = frac.sort_values(["window", "source", "target", "dist_from_source"], kind="stable").reset_index(drop=True)
    assert (f.fraction == 1.0).all()
    w, s, t, v = (f[c].to_numpy() for c in ("window", "source", "target", "node"))
    key = (w * N + s) * N + t
    same = key[1:] == key[:-1]
    a, b = v[:-1][same], v[1:][same]
    e = pd.DataFrame({"window": w[:-1][same], "g": lab.group[t[:-1][same]], "i": np.minimum(a, b),
                      "j": np.maximum(a, b)})
    edges = Counter()
    for (ww, g, i, j), n in e.groupby(["window", "g", "i", "j"]).size().items():
        edges[(ww, g, i, j)] += n
        if g != 0:
            edges[(ww, 0, i, j)] += n
    region = np.zeros((K, len(lab.groups), len(lab.member)))
    inner = (v != s) & (v != t)
    for r, member in enumerate(lab.member):
        hit = pd.DataFrame({"key": key, "window": w, "g": lab.group[t]})[inner & member[v]].drop_duplicates("key")
        for (ww, g), n in hit.groupby(["window", "g"]).size().items():
            region[ww, g, r] += n
            if g != 0:
                region[ww, 0, r] += n
    return edges, region


def window_array(t, col, K):
    """[window, node] values of a package table that has one row per window and node."""
    tw = t[t.window >= 0]
    assert len(tw) == K * N and not tw.duplicated(["window", "node"]).any()
    a = np.full((K, N), np.nan)
    a[tw.window.to_numpy(), tw.node.to_numpy()] = tw[col].to_numpy()
    return a


def run_array(t, col):
    """[node] run values (window = -1) of a package table."""
    tr = t[t.window == -1]
    assert len(tr) == N and not tr.node.duplicated().any()
    a = np.full(N, np.nan)
    a[tr.node.to_numpy()] = tr[col].to_numpy()
    return a


def comp_rank(x, eligible):
    """Competition rank among the eligible residues with a positive value: 1 + the number of them with a larger
    value; values within EPS count as equal (the rule of rank_routers.py). NaN where a residue is not ranked."""
    rank = np.full(x.shape, np.nan)
    idx = np.flatnonzero(eligible & np.isfinite(x) & (x > EPS))
    v = x[idx]
    rank[idx] = 1 + (v[None, :] > v[:, None] + EPS).sum(axis=1)
    return rank


def read_run(run):
    """The tables of one run."""
    d = S.results / run
    for folder in FOLDERS:
        check("V1 runs", f"{run}/{folder}/manifest.json", (d / folder / "manifest.json").is_file())
    pq = lambda *p: pd.read_parquet(source(d.joinpath(*p)))                                          # noqa: E731
    t = {"paths": pq("paths", "optimal_paths.parquet"), "frac": pq("paths", "path_fractions.parquet"),
         "hop": pq("paths_hop", "optimal_paths.parquet"),
         "bet": pq("betweenness", "betweenness.parquet"), "bet_hop": pq("betweenness_hop", "betweenness.parquet"),
         "plain": pq("shuffle", "shuffle_residues.parquet"), "plain_pairs": pq("shuffle", "shuffle_pairs.parquet"),
         "strat": pq("shuffle_stratified", "shuffle_residues.parquet"),
         "strat_pairs": pq("shuffle_stratified", "shuffle_pairs.parquet"),
         "ko_w": pq("knockout", "knockout_windows.parquet"), "ko_r": pq("knockout", "knockout_run.parquet"),
         "routes": pq("routes", "routes.parquet"), "route_shares": pq("routes", "route_shares.parquet"),
         "occ": pq("routes", "occupancy_mean.parquet"),
         "top": pd.read_csv(source(d / "routers" / "top_routers.csv")),
         "top_hop": pd.read_csv(source(d / "routers_hop" / "top_routers.csv")),
         "top_n": json.loads((d / "routers" / "manifest.json").read_text()).get("config", {}).get("top"),
         "edges": pd.read_parquet(source(S.inputs / run / "edges.parquet"))}
    t["entry_mean"] = pq("routes", "entry_mean.parquet") if (d / "routes" / "entry_mean.parquet").is_file() else None
    return t


class Data:
    """Everything counted or read for the runs. Per run: arrays [window, ...]; group index 0 = all targets."""

    def __init__(self, lab):
        R, G = len(S.runs), len(lab.groups)
        self.lab, self.K = lab, []
        names = ("npairs", "inter", "at_end", "region", "entry", "exit", "multi", "own", "own_group", "occ")
        for name in names:
            setattr(self, name, [])
        self.B = {x: np.zeros((R, N)) for x in ("weighted", "hop")}         # run values of the package
        self.Bw = {x: [] for x in ("weighted", "hop")}                      # per run [window, node]
        self.sh = {x: {col: np.zeros((R, N)) for col in ("B_null_mean", "B_null_sd", "z", "p_high", "p_low")}
                   for x in ("plain", "strat")}
        for x in self.sh:
            self.sh[x]["pw_high"], self.sh[x]["pw_low"] = [], []
        self.n_shuffles = None
        self.ko = {c: [] for c in ("n_pairs", "n_increased", "n_disconnected", "max_delta")}   # per run [w, g, node]
        self.ko_run = {"mean_delta": np.zeros((R, G, N)), "n_windows_delta": np.zeros((R, G, N)),
                       "listed": np.zeros((R, N), dtype=bool)}
        counters = {c: [] for c in ("edge", "soft", "cross", "route")}
        self.length_of = []
        self.pair_tests = {}                                                # run -> the two shuffle pair tables
        pairs, ties, not_unique = [], 0, 0
        for r, run in enumerate(S.runs):
            t = read_run(run)
            p, h, e = t["paths"], t["hop"], t["edges"]
            K = int(e.window.max()) + 1
            self.K.append(K)
            check("V1 runs", f"{run}: windows 0 to {K - 1} in the edge table and in the path table",
                  sorted(e.window.unique()) == list(range(K)) and sorted(p.window.unique()) == list(range(K)))
            multiple = int((p.n_shortest_paths[p.reachable] > 1).sum())
            not_unique += multiple
            check("V2 unique paths", f"{run}: one optimal path for every pair with a path (weighted length)",
                  multiple == 0, f"{multiple} pairs have several optimal paths: the counts of this script follow one "
                  "path per pair and are valid only for unique paths (references/summary-tables.md, section 2)")
            pair = ["window", "source", "target"]
            ok = np.array_equal(p[pair].to_numpy(), h[pair].to_numpy())
            check("V7 identities", f"{run}: a pair has a path with the hop length exactly when it has one with the "
                  "weighted length", ok and np.array_equal(p.reachable.to_numpy(), h.reachable.to_numpy()))
            total = lab.pairs_of["all"]
            check("V1 runs", f"{run}: {total:,} pairs in each of {K} windows, the sources and targets of endpoints.csv",
                  len(p) == K * total and p.groupby("window").size().eq(total).all()
                  and set(p.source) == set(lab.sources) and set(p.target) == set(lab.targets))
            raw = e[S.len_col].to_numpy(dtype=float) if S.len_col else -np.log(e.gc.to_numpy(dtype=float))
            check("V1 inputs", f"{run}: the length of every edge equals -ln(gc)",
                  close(raw / -np.log(e.gc.to_numpy(dtype=float)), np.ones(len(e)), 1e-9))
            edges2, region2 = second_route(lab, t["frac"], K)
            bad = Counter()
            per = {name: [] for name in names}
            for name in counters:
                counters[name].append([])
            self.length_of.append([])
            ei, ej, ew = e.node_i.to_numpy(), e.node_j.to_numpy(), e.window.to_numpy()
            for w in range(K):
                sel = (p.window == w).to_numpy() & p.reachable.to_numpy()
                m = ew == w
                length_of = dict(zip(zip(ei[m].tolist(), ej[m].tolist()), raw[m].tolist()))
                self.length_of[r].append(length_of)
                c, rows, b = count_window(lab, p[sel], h.length[sel].to_numpy().astype(int), length_of)
                bad.update(b)
                for name in names:
                    per[name].append(c["pairs" if name == "npairs" else name])
                for name in counters:
                    counters[name][r].append(c[name])
                rows.insert(0, "window", w)
                rows.insert(0, "run", run)
                pairs.append(rows)
                first = {(w, g, i, j): n for g in range(G) for (i, j), n in c["edge"][g].items()}
                second = {k: n for k, n in edges2.items() if k[0] == w}
                check("V8 second route", f"{run} window {w}: edge counts from path_fractions equal those from the "
                      "path column", first == second, f"{len(first)} against {len(second)} entries")
                check("V8 second route", f"{run} window {w}: region counts from path_fractions equal those from "
                      "the path column", np.array_equal(c["region"], region2[w]))
            for name in names:
                getattr(self, name).append(np.array(per[name]))
            run_pairs = pd.concat(pairs[-K:], ignore_index=True)
            check("V3 paths", f"{run}: every stored path is a path of its window, with the stated length and weakest "
                  "step", sum(bad.values()) == 0 and len(run_pairs) == int(p.reachable.sum()), dict(bad))
            check("V7 identities", f"{run}: no path has fewer steps than the hop distance",
                  bool((run_pairs.h >= 0).all()))
            check("V1 runs", f"{run}: some pair has a path in every window",
                  bool((self.npairs[r][:, 0] > 0).all()), "a window without any path: the run cannot be summarized "
                  "(references/running.md, section 6)")
            ties += int(run_pairs.tie.sum())
            self.pair_tests[run] = {x: t[x + "_pairs"] for x in ("plain", "strat")}
            self.read_package(r, run, t, K)
            self.check_package(r, run, t, counters["route"][r], run_pairs, K)
        self.pairs = pd.concat(pairs, ignore_index=True)
        self.pairs.insert(1, "condition", self.pairs.run.map(S.cond_of))
        self.empty_group_windows = int(sum((n[:, 1:] == 0).sum() for n in self.npairs))
        mid = ~lab.end                # an end residue that is an end of every pair has no router share (NaN)
        check("V1 runs", "the router share of the run is defined for every residue that is not a source or target",
              bool(np.isfinite(self.B["weighted"][:, mid]).all() and np.isfinite(self.B["hop"][:, mid]).all()))
        self.soft_ties = ties
        self.index_edges(counters)

    def read_package(self, r, run, t, K):
        """Betweenness, shuffle and knockout tables of the package as arrays."""
        lab, G = self.lab, len(self.lab.groups)
        for x, key in (("weighted", "bet"), ("hop", "bet_hop")):
            self.Bw[x].append(window_array(t[key], "betweenness", K))
            self.B[x][r] = run_array(t[key], "betweenness")
        for x in ("plain", "strat"):
            for col in ("B_null_mean", "B_null_sd", "z", "p_high", "p_low"):
                self.sh[x][col][r] = run_array(t[x], col)
            self.sh[x]["pw_high"].append(window_array(t[x], "p_high", K))
            self.sh[x]["pw_low"].append(window_array(t[x], "p_low", K))
            check("V4 betweenness", f"{run}: B_obs of the {x} shuffle table equals the betweenness table",
                  close(window_array(t[x], "B_obs", K), self.Bw["weighted"][r]) and
                  close(run_array(t[x], "B_obs"), self.B["weighted"][r]))
            n = json.loads((S.results / run / ("shuffle" if x == "plain" else "shuffle_stratified") / "manifest.json")
                           .read_text()).get("config", {}).get("n_shuffles")
            check("V1 runs", f"{run}: the same number of shuffles in every run and in both tests",
                  n is not None and self.n_shuffles in (None, n), n)
            self.n_shuffles = n
        kw, kr = t["ko_w"], t["ko_r"]
        g = kw.group.map(lab.groups.index).to_numpy()
        for col in self.ko:
            a = np.zeros((K, G, N))
            a[kw.window.to_numpy(), g, kw.node.to_numpy()] = kw[col].to_numpy()
            self.ko[col].append(a)
        g = kr.group.map(lab.groups.index).to_numpy()
        for col in ("mean_delta", "n_windows_delta"):
            self.ko_run[col][r, g, kr.node.to_numpy()] = kr[col].to_numpy()
        self.ko_run["listed"][r, kr.node.unique()] = True
        check("V7 identities", f"{run}: the knockout lists no source or target, and every listed residue for every "
              "group", not lab.end[kr.node.unique()].any() and len(kr) == G * kr.node.nunique())

    def check_package(self, r, run, t, route_counts, run_pairs, K):
        """V4 to V7 for one run: the counts from the stored paths against the tables of the package."""
        lab, n = self.lab, self.npairs[r]
        G = len(lab.groups)
        # V4: B_w(v) = pairs with v between the ends / pairs without v at an end
        with np.errstate(invalid="ignore", divide="ignore"):                # 0 / 0 for an end of every pair
            mine = self.inter[r][:, 0, :] / (n[:, 0, None] - self.at_end[r])
        check("V4 betweenness", f"{run}: B of every residue and window counted from the stored paths equals "
              "betweenness.parquet", close(mine, self.Bw["weighted"][r]), maxdiff(mine, self.Bw["weighted"][r]))
        for x in ("weighted", "hop"):
            check("V4 betweenness", f"{run}: the run value is the mean of the window values ({x})",
                  close(self.Bw[x][r].mean(axis=0), self.B[x][r]))
        # V5: ranks
        if t["top_n"] == S.top:
            for x, key in (("weighted", "top"), ("hop", "top_hop")):
                rank = comp_rank(self.B[x][r], ~lab.end)
                keep = np.flatnonzero(rank <= S.top)
                top = t[key].sort_values("node")
                ok = np.array_equal(top.node.to_numpy(), keep) and np.array_equal(top["rank"].to_numpy(), rank[keep]) \
                    and close(top.betweenness.to_numpy(), self.B[x][r][keep]) and \
                    np.array_equal(top.n_windows_on_path.to_numpy(), (self.Bw[x][r][:, keep] > 0).sum(axis=0))
                check("V5 ranks", f"{run}: ranks, values and windows on a path equal top_routers.csv ({x})", ok)
        else:
            check("V5 ranks", f"{run}: the router ranking was run with --top {t['top_n']}, study.json has top "
                  f"{S.top}; give both the same number", False)
        # V6: entry shares, routes, occupancy
        tables = [("occupancy", t["occ"], "domain", self.occ[r], lab.domains)]
        if lab.has_region:
            check("V6 entry and routes", f"{run}: the package wrote entry shares", t["entry_mean"] is not None)
            tables.append(("entry shares", t["entry_mean"], "module", self.entry[r], lab.modules))
        for name, tab, col, counts, labels in tables:
            share = ratio(counts, n)
            pk = np.where(np.isnan(share), np.nan, 0.0)                     # a label on no path is not listed
            pk = np.concatenate([pk, np.where(np.isnan(share).all(axis=0), np.nan, 0.0)[None]])
            pk[tab.window.to_numpy(), tab.group.map(lab.groups.index).to_numpy(),
               tab[col].map(labels.index).to_numpy()] = tab[tab.columns[-1]].to_numpy()
            check("V6 entry and routes", f"{run}: {name} counted from the stored paths equal the package table",
                  close(share, pk[:K]) and close(wmean(share), pk[K]), maxdiff(share, pk[:K]))
        rt = t["routes"].merge(run_pairs[["window", "source", "target", "group", "route"]],
                               on=["window", "source", "target"], how="outer", indicator=True)
        check("V6 entry and routes", f"{run}: the route of every pair equals routes.parquet",
              bool((rt._merge == "both").all() and (rt.route_x == rt.route_y).all()
                   and (rt.group_x == rt.group_y).all()))
        rs = t["route_shares"]
        mine = pd.DataFrame([(w, lab.groups[g], route, c / n[w, g]) for w in range(K) for g in range(G)
                             for route, c in route_counts[w][g].items()], columns=["window", "group", "route", "mine"])
        both = rs[rs.window >= 0].merge(mine, on=["window", "group", "route"], how="outer")
        with_pairs = pd.DataFrame([(lab.groups[g], int((n[:, g] > 0).sum())) for g in range(G)], columns=["group", "k"])
        runv = mine.groupby(["group", "route"]).mine.sum().rename("mine").reset_index().merge(with_pairs, on="group")
        runv["mine"] = runv.mine / runv.k
        bothr = rs[rs.window == -1].merge(runv, on=["group", "route"], how="outer")
        check("V6 entry and routes", f"{run}: route shares counted from the stored paths equal route_shares.parquet",
              close(both.share.fillna(0), both.mine.fillna(0)) and close(bothr.share.fillna(0), bothr.mine.fillna(0)))
        # V7: knockout against the counts; lengthened + lost = the pairs through the residue
        through = self.ko["n_increased"][r] + self.ko["n_disconnected"][r]
        keep = self.ko["n_pairs"][r] + self.ko["n_disconnected"][r]
        on_path = through > 0
        check("V7 identities", f"{run}: knockout, pairs lengthened + pairs lost = pairs through the residue",
              np.array_equal(through[:, :, ~lab.end], self.inter[r][:, :, ~lab.end]))
        check("V7 identities", f"{run}: knockout, pairs that keep a path + pairs lost = pairs with a path",
              np.array_equal(keep[on_path], np.broadcast_to(n[:, :, None], keep.shape)[on_path]))

    def index_edges(self, counters):
        """Edge, weakest-step, first-crossing and route shares as arrays over the edges and routes that occur."""
        R, G = len(S.runs), len(self.lab.groups)
        used = sorted({e for r in range(R) for w in range(self.K[r]) for g in range(G) for e in counters["edge"][r][w][g]})
        self.edges = used
        col = {e: k for k, e in enumerate(used)}
        routes = sorted({x for r in range(R) for w in range(self.K[r]) for g in range(G) for x in counters["route"][r][w][g]})
        self.routes = routes
        rcol = {x: k for k, x in enumerate(routes)}
        self.f, self.q, self.u, self.route, self.elen = [], [], [], [], []
        for r in range(R):
            K = self.K[r]
            f, q, u = (np.zeros((K, G, len(used))) for _ in range(3))
            route = np.zeros((K, G, len(routes)))
            elen = np.full((K, len(used)), np.nan)                          # length of the edge in the window
            for w in range(K):
                length_of = self.length_of[r][w]
                elen[w] = [length_of.get(e, np.nan) for e in used]
                for g in range(G):
                    n = self.npairs[r][w, g]
                    if n == 0:
                        f[w, g], q[w, g], u[w, g], route[w, g] = np.nan, np.nan, np.nan, np.nan
                        continue
                    for arr, name in ((f, "edge"), (q, "soft"), (u, "cross")):
                        for e, c in counters[name][r][w][g].items():
                            arr[w, g, col[e]] = c / n
                    for x, c in counters["route"][r][w][g].items():
                        route[w, g, rcol[x]] = c / n
            self.f.append(f); self.q.append(q); self.u.append(u); self.route.append(route); self.elen.append(elen)

    def runs_of(self, per_run):
        """[run, ...] run values of a list of per-run arrays [window, ...]: the mean over the windows of each run."""
        return np.array([wmean(x) for x in per_run])

    def share(self, name):
        """[run, group, ...] run values of a count divided by the pairs of the window and group."""
        return np.array([wmean(ratio(c, n)) for c, n in zip(getattr(self, name), self.npairs)])


# ---------------------------------------------------------------------------------------------------- tables

def by_level(keys, nan=False, **arrays):
    """Rows for every run and every condition from run values [run, key].

    keys: one row per key, in the order of the last axis. A condition row holds the mean over the runs of the
    condition and, beside it, the smallest and the largest of its run values."""
    mean, low, high = (np.nanmean, np.nanmin, np.nanmax) if nan else (np.mean, np.min, np.max)
    out = []
    for r, run in enumerate(S.runs):
        t = keys.copy()
        for k, (name, value) in enumerate((("level", "run"), ("condition", S.cond_of[run]), ("run", run))):
            t.insert(k, name, value)
        for name, x in arrays.items():
            t[name], t[name + "_run_min"], t[name + "_run_max"] = x[r], np.nan, np.nan
        out.append(t)
    for cond, idx in S.cond_runs.items():
        t = keys.copy()
        for k, (name, value) in enumerate((("level", "condition"), ("condition", cond), ("run", ""))):
            t.insert(k, name, value)
        with warnings.catch_warnings():                                    # a key that is NaN in every run stays NaN
            warnings.simplefilter("ignore", category=RuntimeWarning)
            for name, x in arrays.items():
                t[name], t[name + "_run_min"], t[name + "_run_max"] = (mean(x[idx], axis=0), low(x[idx], axis=0),
                                                                        high(x[idx], axis=0))
        out.append(t)
    return pd.concat(out, ignore_index=True)


def group_keys(inner, groups):
    """Key table for arrays [run, group, key]: every group crossed with the rows of inner."""
    return pd.concat([inner.assign(group=g) for g in groups], ignore_index=True)[["group", *inner.columns]]


def quantiles(x, prefix):
    out = {f"{prefix}_min": float(np.min(x))}
    out.update({f"{prefix}_{name}": float(np.quantile(x, q)) for name, q in QUANTILES.items()})
    out[f"{prefix}_max"] = float(np.max(x))
    return out


def pooled(p):
    """Statistics over the pairs p that are taken over the pairs together."""
    if len(p) == 0:
        return {}
    out = quantiles(p.d.to_numpy(), "d")
    out.update({"n_median": float(np.median(p.n)), "n_max": int(p.n.max()), "n_min_median": float(np.median(p.n_min)),
                "c_median": float(np.median(p.c)), "soft_ties": int(p.tie.sum())})
    return out


def shares(p, total, lab):
    """Shares and means of one window that are averaged over windows and runs."""
    if len(p) == 0:
        return {"share_with_path": 0.0}
    out = {"share_with_path": len(p) / total, "share_h0": float((p.h == 0).mean()), "h_mean": float(p.h.mean()),
           "share_c_ge_0.5": float((p.c >= 0.5).mean())}
    out.update({col: float((p.soft_class == k).mean()) for k, col in enumerate(lab.soft_cols)})
    return out


def paths_table(D, times):
    """paths.csv: one row per window, run and condition, and per group."""
    lab = D.lab
    share_cols = ["share_with_path", "share_h0", "h_mean", "share_c_ge_0.5"] + lab.soft_cols
    mean = lambda v: float(np.nanmean(v)) if np.isfinite(v).any() else np.nan                         # noqa: E731
    rows = []
    for g in lab.groups:
        total = lab.pairs_of[g]
        P = D.pairs if g == "all" else D.pairs[D.pairs.group == g]
        run_rows = {}
        for r, run in enumerate(S.runs):
            pr = P[P.run == run]
            win = []
            for w in range(D.K[r]):
                pw = pr[pr.window == w]
                row = {"level": "window", "condition": S.cond_of[run], "run": run, "window": w, "group": g}
                if times is not None:
                    row.update(times.loc[(run, w)].to_dict())
                row.update({"pairs": total, "pairs_with_path": len(pw), **shares(pw, total, lab), **pooled(pw)})
                row["d_window_median_min"] = row["d_window_median_max"] = row.get("d_median", np.nan)
                win.append(row)
            rows += win
            med = np.array([x.get("d_median", np.nan) for x in win], dtype=float)
            run_rows[run] = {"level": "run", "condition": S.cond_of[run], "run": run, "group": g,
                             "pairs": D.K[r] * total, "pairs_with_path": len(pr),
                             **{c: mean(np.array([x.get(c, np.nan) for x in win], dtype=float)) for c in share_cols},
                             **pooled(pr), "d_window_median_min": float(np.nanmin(med)) if np.isfinite(med).any() else np.nan,
                             "d_window_median_max": float(np.nanmax(med)) if np.isfinite(med).any() else np.nan,
                             "_medians": med[np.isfinite(med)].tolist()}
            rows.append({k: v for k, v in run_rows[run].items() if k != "_medians"})
        for cond, idx in S.cond_runs.items():
            rr = [run_rows[S.runs[i]] for i in idx]
            pc = P[P.condition == cond]
            med = [m for x in rr for m in x["_medians"]]
            row = {"level": "condition", "condition": cond, "run": "", "group": g,
                   "pairs": total * sum(D.K[i] for i in idx), "pairs_with_path": len(pc), **pooled(pc),
                   "d_window_median_min": min(med) if med else np.nan, "d_window_median_max": max(med) if med else np.nan}
            for c in share_cols:
                v = np.array([x[c] for x in rr], dtype=float)
                ok = np.isfinite(v).any()
                row[c], row[c + "_run_min"], row[c + "_run_max"] = (float(np.nanmean(v)), float(np.nanmin(v)),
                                                                    float(np.nanmax(v))) if ok else (np.nan,) * 3
            rows.append(row)
    t = pd.DataFrame(rows)
    if S.kbt:
        for c in [c for c in t.columns if c.startswith("d_")]:              # path stiffness at the same quantiles
            t["K_" + c] = S.kbt / t[c]
    first = [c for c in ["level", "condition", "run", "window", "group"] + ([] if times is None else list(times.columns))
             + ["pairs", "pairs_with_path"] if c in t.columns]
    t = t[first + [c for c in t.columns if c not in first]]
    return t.sort_values("level", key=lambda s: s.map(LEVELS), kind="stable").reset_index(drop=True), share_cols


def shuffle_columns(D, x, r, nodes):
    s = D.sh[x]
    p_min = 1 / (D.n_shuffles + 1)
    return {f"{x}_null_mean": s["B_null_mean"][r, nodes], f"{x}_null_sd": s["B_null_sd"][r, nodes],
            f"{x}_z": s["z"][r, nodes], f"{x}_p_high": s["p_high"][r, nodes], f"{x}_p_low": s["p_low"][r, nodes],
            f"{x}_windows_p_high_0.05": (s["pw_high"][r][:, nodes] <= P_LEVEL).sum(axis=0),
            f"{x}_windows_p_high_min": (s["pw_high"][r][:, nodes] <= p_min + EPS).sum(axis=0),
            f"{x}_windows_p_low_0.05": (s["pw_low"][r][:, nodes] <= P_LEVEL).sum(axis=0),
            f"{x}_windows_p_low_min": (s["pw_low"][r][:, nodes] <= p_min + EPS).sum(axis=0)}


def knockout_shares(D):
    """Run values [run, group, node] of the knockout: pairs lengthened and pairs lost as shares of the pairs of the
    group, the largest added length, and the mean added length of the package."""
    lengthened = np.array([wmean(ratio(a, n)) for a, n in zip(D.ko["n_increased"], D.npairs)])
    lost = np.array([wmean(ratio(a, n)) for a, n in zip(D.ko["n_disconnected"], D.npairs)])
    largest = np.array([np.fmax.reduce(a, axis=0) for a in D.ko["max_delta"]])   # a window without a kept pair: NaN
    return D.ko_run["mean_delta"].copy(), lengthened, lost, largest


def router_tables(D, other):
    """routers_runs.csv, routers_conditions.csv, routers_top.csv, end_residues.csv."""
    lab, R, Kmax = D.lab, len(S.runs), max(D.K)
    Bs, Bh = D.B["weighted"], D.B["hop"]
    on = (Bs > 0).any(axis=0) | (Bh > 0).any(axis=0)                        # on a path of some run
    nodes = np.flatnonzero((on | (other > 0).any(axis=0)) & ~lab.end)
    ko_mean, ko_len, ko_lost, ko_max = knockout_shares(D)
    rank = {x: np.array([comp_rank(B[r], ~lab.end) for r in range(R)])
            for x, B in (("weighted", Bs), ("hop", Bh), ("other", other))}
    runs = []
    for r, run in enumerate(S.runs):
        t = lab.cols(nodes)
        t.insert(0, "run", run)
        t.insert(0, "condition", S.cond_of[run])
        t["B"] = Bs[r, nodes]
        for w in range(Kmax):
            t[f"B_w{w}"] = D.Bw["weighted"][r][w, nodes] if w < D.K[r] else np.nan
        t["windows_on_path"] = (D.Bw["weighted"][r][:, nodes] > 0).sum(axis=0)
        t["rank"], t["in_router_set"] = rank["weighted"][r, nodes], rank["weighted"][r, nodes] <= S.top
        t["B_hop"], t["rank_hop"] = Bh[r, nodes], rank["hop"][r, nodes]
        t["in_router_set_hop"] = rank["hop"][r, nodes] <= S.top
        for x in ("plain", "strat"):
            for name, v in shuffle_columns(D, x, r, nodes).items():
                t[name] = v
        t["ko_mean_delta"], t["ko_windows_delta"] = ko_mean[r, 0, nodes], D.ko_run["n_windows_delta"][r, 0, nodes]
        t["ko_lengthened"], t["ko_lost"], t["ko_max_delta"] = ko_len[r, 0, nodes], ko_lost[r, 0, nodes], \
            ko_max[r, 0, nodes]
        if S.other:
            t["B_other"], t["rank_other"] = other[r, nodes], rank["other"][r, nodes]
            t["in_router_set_other"] = rank["other"][r, nodes] <= S.top
        runs.append(t)
    runs = pd.concat(runs, ignore_index=True)

    cond, crank = [], {}
    for c, idx in S.cond_runs.items():
        t = lab.cols(nodes)
        t.insert(0, "condition", c)
        crank[c] = {}
        for x, B, name in (("weighted", Bs, "B"), ("hop", Bh, "B_hop"), ("other", other, "B_other")):
            mean = B[idx].mean(axis=0)
            crank[c][x] = comp_rank(mean, ~lab.end)
            if x == "other" and not S.other:
                continue
            t[name], t[name + "_run_min"], t[name + "_run_max"] = mean[nodes], B[idx].min(axis=0)[nodes], \
                B[idx].max(axis=0)[nodes]
            suffix = name[1:]
            t["rank" + suffix], t["in_router_set" + suffix] = crank[c][x][nodes], crank[c][x][nodes] <= S.top
            if x == "weighted":
                t["runs_in_router_set"] = (rank["weighted"][idx][:, nodes] <= S.top).sum(axis=0)
                t["runs"] = len(idx)
        for x in ("plain", "strat"):
            with np.errstate(all="ignore"):
                z = D.sh[x]["z"][idx][:, nodes]
                t[f"{x}_z_mean"] = [np.nan if np.isnan(col).all() else np.nanmean(col) for col in z.T]
            t[f"{x}_runs_p_high_0.05"] = (D.sh[x]["p_high"][idx][:, nodes] <= P_LEVEL).sum(axis=0)
        cond.append(t)
    cond = pd.concat(cond, ignore_index=True)
    cols = list(cond.columns)                                              # weighted, hop, shuffle, then the other
    other_cols = [c for c in cols if c.endswith("_other")]
    cond = cond[[c for c in cols if c not in other_cols] + other_cols]

    member = np.zeros(N, dtype=bool)
    for c in S.conds:
        member |= crank[c]["weighted"] <= S.top
    top_nodes = np.flatnonzero(member)
    top = lab.cols(top_nodes)
    for c in S.conds:
        top[f"B_{slug(c)}"] = Bs[S.cond_runs[c]].mean(axis=0)[top_nodes]
        top[f"rank_{slug(c)}"] = crank[c]["weighted"][top_nodes]
    top["conditions_in_router_set"] = sum((crank[c]["weighted"][top_nodes] <= S.top).astype(int) for c in S.conds)

    # end residues: B as the package defines it, in a table of their own
    enodes = np.flatnonzero(on & lab.end)
    ekeys = lab.cols(enodes)
    ekeys["target_group"] = lab.table.target_group.to_numpy()[enodes]
    ends = by_level(ekeys, nan=True, B=Bs[:, enodes], B_hop=Bh[:, enodes])
    for w in range(Kmax):
        ends[f"B_w{w}"] = np.nan
        for r, run in enumerate(S.runs):
            if w < D.K[r]:
                ends.loc[(ends.level == "run") & (ends.run == run), f"B_w{w}"] = D.Bw["weighted"][r][w, enodes]
    return runs, cond, top, ends, nodes, rank, crank


def groups_table(D, nodes):
    """routers_groups.csv: b(v; g), the share of the paths to one target group through the residue."""
    b = D.share("inter")[:, 1:, :][:, :, nodes]                             # [run, group, node]
    keys = group_keys(D.lab.cols(nodes), D.lab.groups[1:])
    return by_level(keys, nan=True, b=b.reshape(len(S.runs), -1))


def regions_table(D):
    """regions.csv: share of the paths through each domain and each named region."""
    g = D.share("region")                                                   # [run, group, region]
    keys = group_keys(D.lab.regions, D.lab.groups)
    return by_level(keys, nan=True, share=g.reshape(len(S.runs), -1))


def edge_info(D, edges):
    lab = D.lab.table
    i, j = np.array([e[0] for e in edges], dtype=int), np.array([e[1] for e in edges], dtype=int)
    return pd.DataFrame({"node_i": i, "node_j": j, "node_id_i": lab.node_id.to_numpy()[i],
                         "node_id_j": lab.node_id.to_numpy()[j], "residue_i": lab.residue.to_numpy()[i],
                         "residue_j": lab.residue.to_numpy()[j], "domain_i": lab.domain.to_numpy()[i],
                         "domain_j": lab.domain.to_numpy()[j],
                         "class": [D.lab.class_names[D.lab.edge_class(a, b)] for a, b in edges]})


def edges_tables(D):
    """edges.csv, edges_summary.csv and crossings.csv."""
    lab, R, G, E, Kmax = D.lab, len(S.runs), len(D.lab.groups), len(D.edges), max(D.K)
    f, q, u = D.runs_of(D.f), D.runs_of(D.q), D.runs_of(D.u)                # [run, group, edge]
    info = edge_info(D, D.edges)
    info["edge"] = np.arange(E)

    def with_length(t):
        """Windows of the run or condition in which the pair is an edge, and its length there; per window for a
        run row. A pair that is an edge in none of them has no length (NaN)."""
        cols = t.edge.to_numpy()
        n, lo, med, hi = (np.full(len(t), np.nan) for _ in range(4))
        scopes = [(("run", run), D.elen[r]) for r, run in enumerate(S.runs)] + \
                 [(("condition", c), np.vstack([D.elen[i] for i in idx])) for c, idx in S.cond_runs.items()]
        for (level, name), v in scopes:
            sel = ((t.level == level) & ((t.run if level == "run" else t.condition) == name)).to_numpy()
            x = v[:, cols[sel]]
            n[sel] = np.isfinite(x).sum(axis=0)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", category=RuntimeWarning)
                lo[sel], med[sel], hi[sel] = np.nanmin(x, axis=0), np.nanmedian(x, axis=0), np.nanmax(x, axis=0)
        t["windows_edge"], t["len_min"], t["len_median"], t["len_max"] = n, lo, med, hi
        for w in range(Kmax):
            t[f"len_w{w}"] = np.nan
            for r, run in enumerate(S.runs):
                if w < D.K[r]:
                    sel = ((t.level == "run") & (t.run == run)).to_numpy()
                    t.loc[sel, f"len_w{w}"] = D.elen[r][w, cols[sel]]
        return t.drop(columns="edge")

    keys = group_keys(info, lab.groups)
    used = (np.nan_to_num(f) > 0).any(axis=0).reshape(-1)                    # edge used by the group in some run
    t = by_level(keys[used].reset_index(drop=True), nan=True, f=f.reshape(R, -1)[:, used], q=q.reshape(R, -1)[:, used])
    edges = with_length(t.drop(columns=["q_run_min", "q_run_max"]))

    crossings = None
    if lab.has_region:
        first = (np.nan_to_num(u) > 0).any(axis=0).reshape(-1)
        c = by_level(keys[first].reset_index(drop=True), nan=True, u=u.reshape(R, -1)[:, first])
        i_inside = lab.in_region[c.node_i.to_numpy()]
        for name in ("node", "node_id", "residue", "domain"):
            a, b = c[f"{name}_i"].to_numpy(), c[f"{name}_j"].to_numpy()
            c[f"{name}_in"], c[f"{name}_out"] = np.where(i_inside, a, b), np.where(i_inside, b, a)
        check("V7 identities", "every first crossing joins a residue outside the target region to one inside",
              bool((lab.in_region[c.node_in.to_numpy().astype(int)] & ~lab.in_region[c.node_out.to_numpy().astype(int)]).all()))
        crossings = with_length(c.drop(columns=[x for x in c.columns if x.endswith(("_i", "_j"))]))

    rows = []
    scopes = [("run", S.cond_of[run], run, f[r]) for r, run in enumerate(S.runs)] + \
             [("condition", c_, "", wmean(f[idx])) for c_, idx in S.cond_runs.items()]
    for level, cond, run, x in scopes:
        for g, name in enumerate(lab.groups):
            v = np.sort(np.nan_to_num(x[g]))[::-1]
            rows.append({"level": level, "condition": cond, "run": run, "group": name, "edges_used": int((v > 0).sum()),
                         "edges_ge_1pct": int((v >= 0.01).sum()),
                         "top20_part": float(v[:20].sum() / v.sum()) if v.sum() > 0 else np.nan,
                         "mean_steps": float(v.sum()) if v.sum() > 0 else np.nan})
    return edges, pd.DataFrame(rows), crossings


def entry_exit_table(D):
    """entry_exit.csv: entry module, exit domain and chain, entry through the module of the own target, and paths
    with more than one edge between the target region and the rest."""
    lab = D.lab
    entry, exit_ = D.share("entry"), D.share("exit")                        # [run, group, module], [.., domain]
    parts, kinds = [], []
    for k, name in enumerate(lab.modules):
        parts.append(entry[:, :, k]); kinds.append(("entry module", name))
    for name, members in S.module_groups.items():
        parts.append(sum(entry[:, :, lab.modules.index(x)] for x in members)); kinds.append(("entry module group", name))
    outside = [k for k, d in enumerate(lab.domains) if not lab.in_region[lab.dom == k].all()]
    for k in outside:
        parts.append(exit_[:, :, k]); kinds.append(("exit domain", lab.domains[k]))
    chain_of = lab.table.groupby("domain", sort=False).chain.agg(lambda s: s.iloc[0] if s.nunique() == 1 else "")
    chains = list(dict.fromkeys(chain_of[lab.domains[k]] for k in outside))
    if all(chains) and len(chains) < len(outside):                          # several domains per chain
        for ch in chains:
            parts.append(sum(exit_[:, :, k] for k in outside if chain_of[lab.domains[k]] == ch))
            kinds.append(("exit chain", ch))
    parts.append(D.share("own")); kinds.append(("entry through the module of the target", ""))
    if S.module_groups:
        parts.append(D.share("own_group")); kinds.append(("entry through the module group of the target", ""))
    parts.append(D.share("multi")); kinds.append(("more than one edge into the target region", ""))
    x = np.stack(parts, axis=2)                                              # [run, group, kind]
    keys = group_keys(pd.DataFrame(kinds, columns=["kind", "name"]), lab.groups)
    return by_level(keys, nan=True, share=x.reshape(len(S.runs), -1)), entry, exit_


def routes_tables(D):
    """routes.csv and occupancy.csv."""
    lab, R = D.lab, len(S.runs)
    route = D.runs_of(D.route)                                              # [run, group, route]
    keys = group_keys(pd.DataFrame({"route": D.routes, "n_domains": [x.count(SEP) + 1 for x in D.routes]}), lab.groups)
    used = (np.nan_to_num(route) > 0).any(axis=0).reshape(-1)
    routes = by_level(keys[used].reset_index(drop=True), nan=True, share=route.reshape(R, -1)[:, used])
    occupancy = by_level(group_keys(pd.DataFrame({"domain": lab.domains}), lab.groups), nan=True,
                         occupancy=D.share("occ").reshape(R, -1))
    return routes, occupancy


def condition_changes(D):
    """condition_changes.csv, for the weighted and the hop length: every other condition against the runs of the
    reference condition. Change: the mean of the condition differs from the mean of the reference runs by at least
    min_change, and every run of the condition lies above the largest, or below the smallest, reference run.
    Consistent: in addition every window value of the condition lies beyond every reference window value."""
    lab, ref = D.lab, S.cond_runs[S.reference]
    others = [c for c in S.conds if c != S.reference]
    out = []
    for x in ("weighted", "hop"):
        B, Bw = D.B[x], D.Bw[x]
        nodes = np.flatnonzero((B > 0).any(axis=0))
        t = lab.cols(nodes)
        t.insert(0, "length", x)
        ref_w = np.vstack([Bw[i] for i in ref])
        b0 = B[ref].mean(axis=0)
        rmin, rmax = B[ref].min(axis=0), B[ref].max(axis=0)
        wmin, wmax = ref_w.min(axis=0), ref_w.max(axis=0)
        t["b_ref"], t["ref_run_min"], t["ref_run_max"] = b0[nodes], rmin[nodes], rmax[nodes]
        t["ref_window_min"], t["ref_window_max"] = wmin[nodes], wmax[nodes]
        gain_n, loss_n, series = np.zeros(N, dtype=int), np.zeros(N, dtype=int), [b0]
        for cond in others:
            idx = S.cond_runs[cond]
            cw = np.vstack([Bw[i] for i in idx])
            bc = B[idx].mean(axis=0)
            delta = bc - b0
            gain = (delta >= S.min_change - EPS) & (B[idx].min(axis=0) > rmax + EPS)      # equal shares do not count
            loss = (delta <= -S.min_change + EPS) & (B[idx].max(axis=0) < rmin - EPS)
            cons = (gain & (cw.min(axis=0) > wmax + EPS)) | (loss & (cw.max(axis=0) < wmin - EPS))
            tag = slug(cond)
            t[f"b_{tag}"], t[f"delta_{tag}"] = bc[nodes], delta[nodes]
            t[f"change_{tag}"] = (gain.astype(int) - loss.astype(int))[nodes]
            t[f"consistent_{tag}"] = cons[nodes]
            gain_n += gain
            loss_n += loss
            series.append(bc)
        t["conditions_gain"], t["conditions_loss"] = gain_n[nodes], loss_n[nodes]
        t["conditions_change"] = t.conditions_gain + t.conditions_loss
        if S.cond_values and all(c in S.cond_values for c in S.conds):
            s = np.array(series)[:, nodes]
            order = [S.cond_values[S.reference]] + [S.cond_values[c] for c in others]
            t["rho"] = [np.nan if np.ptp(col) == 0 else spearmanr(order, col)[0] for col in np.round(s, 12).T]
        out.append(t)
    return pd.concat(out, ignore_index=True)


def concentration(B, eligible):
    """T_1, T_20 and N_eff over the eligible residues."""
    v = np.sort(B[eligible])[::-1]
    p = v / v.sum()
    return float(v[0]), float(v[:20].sum()), float(1.0 / np.sum(p ** 2))


def overlap_rows(D, other, rank, crank, paths):
    """hop_comparison.csv and other_comparison.csv."""
    lab = D.lab
    el = ~lab.end
    hop, oth = [], []
    scopes = [("run", S.cond_of[run], run, {x: D.B[x][r] for x in D.B} | {"other": other[r]},
               {x: rank[x][r] for x in rank}) for r, run in enumerate(S.runs)]
    scopes += [("condition", c, "", {x: D.B[x][idx].mean(axis=0) for x in D.B} | {"other": other[idx].mean(axis=0)},
                crank[c]) for c, idx in S.cond_runs.items()]
    pt = paths[paths.group == "all"]
    for level, cond, run, B, rk in scopes:
        A, H, O = (set(np.flatnonzero(rk[x] <= S.top)) for x in ("weighted", "hop", "other"))

        def rho(a, b):
            sel = el & ((B[a] > 0) | (B[b] > 0))
            if sel.sum() <= 2:
                return np.nan
            return float(spearmanr(np.round(B[a][sel], 12), np.round(B[b][sel], 12))[0])   # equal shares tie (TIES)
        row = {"level": level, "condition": cond, "run": run}
        p = pt[(pt.level == level) & ((pt.run == run) if level == "run" else (pt.condition == cond))].iloc[0]
        t1, t20, neff = concentration(B["weighted"], el)
        h1, h20, heff = concentration(B["hop"], el)
        hop.append({**row, "routers_weighted": len(A), "routers_hop": len(H), "routers_common": len(A & H),
                    "rho_weighted_hop": rho("weighted", "hop"), "T1": t1, "T20": t20, "N_eff": neff,
                    "T1_hop": h1, "T20_hop": h20, "N_eff_hop": heff, "share_h0": p.share_h0, "h_mean": p.h_mean})
        if S.other:
            oth.append({**row, "routers_weighted": len(A), "routers_other": len(O), "routers_hop": len(H),
                        "common_weighted_other": len(A & O), "common_other_hop": len(O & H),
                        "common_weighted_hop": len(A & H), "common_all_three": len(A & O & H),
                        "rho_weighted_other": rho("weighted", "other"), "rho_other_hop": rho("other", "hop")})
    return pd.DataFrame(hop), pd.DataFrame(oth)


def shuffle_pairs_table(D):
    """shuffle_pairs.csv: the observed lengths against the shuffled ones, per window, run, condition."""
    lab = D.lab
    rows = []
    keys = ["run", "window", "source", "target"]
    share_cols = ("share_p_shorter_0.05", "share_p_longer_0.05")
    for x in ("plain", "strat"):
        sp = pd.concat([t[x].assign(run=run) for run, t in D.pair_tests.items()], ignore_index=True)
        P = D.pairs[keys + ["condition", "group", "d"]].merge(sp[sp.reachable], on=keys, how="left", validate="1:1")
        check("V3 paths", f"d_obs of the {x} pair table equals the stored path length",
              bool(P.d_obs.notna().all()) and len(P) == int(sp.reachable.sum()) and
              close(P.d_obs / P.d, np.ones(len(P)), 1e-9))
        P["ratio"] = P.d / P.d_null_median
        stat = lambda p: {"share_p_shorter_0.05": float((p.p_shorter <= P_LEVEL).mean()),               # noqa: E731
                          "share_p_longer_0.05": float((p.p_longer <= P_LEVEL).mean())}
        pool = lambda p: {"pairs": len(p), "z_median": float(np.nanmedian(p.z)) if len(p) else np.nan,  # noqa: E731
                          "ratio_median": float(np.median(p.ratio)) if len(p) else np.nan}
        for g in lab.groups:
            Pg = P if g == "all" else P[P.group == g]
            runv = {}
            for r, run in enumerate(S.runs):
                pr = Pg[Pg.run == run]
                win = [{"level": "window", "condition": S.cond_of[run], "run": run, "window": w, "group": g,
                        "shuffle": x, **stat(pw), **pool(pw)} for w, pw in pr.groupby("window")]
                rows += win
                runv[run] = {c: float(np.mean([v[c] for v in win])) if win else np.nan for c in share_cols}
                rows.append({"level": "run", "condition": S.cond_of[run], "run": run, "group": g, "shuffle": x,
                             **runv[run], **pool(pr)})
            for cond, idx in S.cond_runs.items():
                row = {"level": "condition", "condition": cond, "run": "", "group": g, "shuffle": x,
                       **pool(Pg[Pg.condition == cond])}
                for c in share_cols:
                    v = np.array([runv[S.runs[i]][c] for i in idx], dtype=float)
                    ok = np.isfinite(v).any()
                    row[c], row[c + "_run_min"], row[c + "_run_max"] = (float(np.nanmean(v)), float(np.nanmin(v)),
                                                                        float(np.nanmax(v))) if ok else (np.nan,) * 3
                rows.append(row)
    t = pd.DataFrame(rows)
    first = ["level", "condition", "run", "window", "group", "shuffle", "pairs"]
    t = t[first + [c for c in t.columns if c not in first]]
    return t.sort_values("level", key=lambda s: s.map(LEVELS), kind="stable").reset_index(drop=True)


def knockout_table(D):
    """knockout.csv: every residue that the package lists, for all targets and per target group."""
    R, lab = len(S.runs), D.lab
    nodes = np.flatnonzero(D.ko_run["listed"].any(axis=0))
    mean, lengthened, lost, largest = knockout_shares(D)
    listed = np.repeat(D.ko_run["listed"][:, None, :], len(lab.groups), axis=1).astype(float)
    keys = group_keys(lab.cols(nodes), lab.groups)
    flat = lambda a: a[:, :, nodes].reshape(R, -1)                                                  # noqa: E731
    t = by_level(keys, nan=True, mean_delta=flat(mean), lengthened=flat(lengthened), lost=flat(lost),
                 max_delta=flat(largest), windows_delta=flat(D.ko_run["n_windows_delta"]), listed=flat(listed))
    t = t.rename(columns={"listed": "runs_listed"}).drop(columns=["listed_run_min", "listed_run_max",
                                                                  "windows_delta_run_min", "windows_delta_run_max"])
    sel = t.level == "condition"
    t.loc[sel, "runs_listed"] = (t.loc[sel, "runs_listed"] * t.loc[sel, "condition"].map(lambda c: len(S.cond_runs[c]))
                                 ).round()
    return t


def other_shares(lab):
    """Router share of every residue and run with another weight on the same contacts (optional table with the
    columns run, node, share; a residue without a row has 0)."""
    other = np.zeros((len(S.runs), N))
    if not S.other:
        return other
    t = pd.read_csv(source((S.root / S.other["file"]).resolve()))
    check("V1 inputs", "the table of the other weight has the columns run, node, share and names every run",
          {"run", "node", "share"} <= set(t.columns) and set(S.runs) <= set(t.run.astype(str)))
    for r, run in enumerate(S.runs):
        tr = t[t.run.astype(str) == run]
        check("V1 inputs", f"{run}: the other weight has one row per residue", not tr.node.duplicated().any())
        other[r, tr.node.to_numpy().astype(int)] = tr.share.to_numpy()
    return other


# ---------------------------------------------------------------------------------------------------- V11

def verify_levels(name, t, keys, values, nan=False):
    """V11: in a table with run and condition rows, every condition value is the mean of the run values of the
    same key, and the two columns beside it their smallest and largest; counted here with pandas from the table."""
    runs = t[t.level == "run"]
    agg = runs.groupby(["condition"] + keys, sort=False, dropna=False)[values].agg(["mean", "min", "max"])
    cond = t[t.level == "condition"].set_index(["condition"] + keys)
    ok, worst = True, 0.0
    for v in values:
        for stat, col in (("mean", v), ("min", v + "_run_min"), ("max", v + "_run_max")):
            if col not in cond.columns:
                continue
            a, b = agg[(v, stat)].reindex(cond.index).to_numpy(dtype=float), cond[col].to_numpy(dtype=float)
            ok &= close(a, b, 1e-12)
            worst = max(worst, maxdiff(a, b))
    check("V11 averages", f"{name}: condition rows are the mean, smallest and largest of their run rows", ok, worst)


def verify_overlaps(hop, oth, runs, cond):
    """V11: hop_comparison.csv and other_comparison.csv recounted with pandas from the two router tables."""
    worst, wrong = 0.0, 0
    for level, tab in (("run", runs), ("condition", cond)):
        for name, t in tab.groupby(level, sort=False):
            h = hop[(hop.level == level) & (hop[level] == name)].iloc[0]
            A, H = (set(t.node[t[c]]) for c in ("in_router_set", "in_router_set_hop"))
            counts = {"routers_weighted": (h, len(A)), "routers_hop": (h, len(H)), "routers_common": (h, len(A & H))}
            pairs = [("B", "B_hop", h, "rho_weighted_hop")]
            if S.other:
                g = oth[(oth.level == level) & (oth[level] == name)].iloc[0]
                O = set(t.node[t.in_router_set_other])
                counts.update({"routers_other": (g, len(O)), "common_weighted_other": (g, len(A & O)),
                               "common_other_hop": (g, len(O & H)), "common_weighted_hop": (g, len(A & H)),
                               "common_all_three": (g, len(A & O & H))})
                pairs += [("B", "B_other", g, "rho_weighted_other"), ("B_other", "B_hop", g, "rho_other_hop")]
            wrong += sum(int(row[c]) != n for c, (row, n) in counts.items())
            values = {}
            for a, b, row, c in pairs:
                sel = (t[a] > 0) | (t[b] > 0)
                if sel.sum() > 2:
                    values[c] = (row, t.loc[sel, a].round(12).corr(t.loc[sel, b].round(12), method="spearman"))
            for col, suffix in (("B", ""), ("B_hop", "_hop")):
                v = t[col].sort_values(ascending=False).to_numpy()
                values["T1" + suffix], values["T20" + suffix] = (h, v[0]), (h, v[:20].sum())
                values["N_eff" + suffix] = (h, v.sum() ** 2 / (v ** 2).sum())
            worst = max([worst] + [abs(float(row[c]) - x) for c, (row, x) in values.items()])
    check("V11 averages", "hop_comparison.csv and other_comparison.csv recounted from the router tables agree",
          wrong == 0 and worst <= 1e-9, f"{wrong} counts differ, largest difference {worst:.1e}")


def verify_changes(changes, runs, ends, D):
    """V11: the flags of condition_changes.csv a second time, by a plain loop over the rows of the written tables."""
    tab = pd.concat([runs, ends[ends.level == "run"]], ignore_index=True)
    k_of = dict(zip(S.runs, D.K))
    windows = lambda rows: [float(row[f"B_w{w}"]) for _, row in rows.iterrows() for w in range(k_of[row.run])]  # noqa: E731
    ref = tab[tab.condition == S.reference]
    others = [c for c in S.conds if c != S.reference]
    bad = 0
    weighted = changes[changes.length == "weighted"].set_index("node")
    for node, row in weighted.iterrows():
        u = ref[ref.node == node]
        if len(u) != len(S.cond_runs[S.reference]):
            bad += 1
            continue
        runvals, winvals = [float(x) for x in u.B], windows(u)
        b0 = sum(runvals) / len(runvals)
        n = 0
        for cond in others:
            fr = tab[(tab.condition == cond) & (tab.node == node)]
            vals = [float(x) for x in fr.B]
            delta = sum(vals) / len(vals) - b0
            change = 0
            if abs(delta) >= S.min_change - EPS:
                if delta > 0 and min(vals) > max(runvals) + EPS:
                    change = 1
                elif delta < 0 and max(vals) < min(runvals) - EPS:
                    change = -1
            w = windows(fr)
            cons = (change == 1 and min(w) > max(winvals) + EPS) or (change == -1 and max(w) < min(winvals) - EPS)
            n += change != 0
            tag = slug(cond)
            bad += change != row[f"change_{tag}"] or cons != bool(row[f"consistent_{tag}"]) or \
                abs(delta - row[f"delta_{tag}"]) > 1e-12
        bad += n != row.conditions_change
    check("V11 averages", "the changes and the consistency flags recounted by a plain loop agree",
          bad == 0, f"{bad} differences over {len(weighted)} residues")


# ---------------------------------------------------------------------------------------------------- numbers

def numbers_table(D, T, share_cols):
    """numbers.csv: values that a report usually quotes. Add rows here when the text needs one that is missing."""
    rows = []
    add = lambda name, value, unit, table: rows.append({"name": name, "value": value, "unit": unit,     # noqa: E731
                                                        "table": table})
    lab, paths = D.lab, T["paths"]
    n = np.concatenate([x[:, 0] for x in D.npairs])
    total = lab.pairs_of["all"]
    add("runs", len(S.runs), "runs", "study.json")
    add("windows", int(sum(D.K)), "windows", "paths.csv")
    add("pairs with a path, all runs", int(n.sum()), "pairs", "paths.csv")
    add("pairs, all runs", int(total * sum(D.K)), "pairs", "paths.csv")
    add("share of pairs with a path, all runs", float(n.sum() / (total * sum(D.K))), "share", "paths.csv")
    add(f"windows with all {total:,} pairs", int((n == total).sum()), "windows", "paths.csv")
    add("fewest pairs with a path in a window", int(n.min()), "pairs", "paths.csv")
    add("windows in which a target group has no pair with a path", D.empty_group_windows, "cases", "paths.csv")
    add("paths with two steps of equal largest length", D.soft_ties, "paths", "paths.csv")
    pc = paths[paths.level == "condition"]
    for _, p in pc.iterrows():
        tag = f"{p.condition}, {p.group}"
        cols = ["d_window_median_min", "d_window_median_max", "d_median"]
        for col in cols + (["K_" + c for c in cols] if S.kbt else []):
            add(f"{col}: {tag}", float(p[col]), "stiffness" if col.startswith("K_") else "length", "paths.csv")
        if p.group == "all":
            for col in ["n_median", "n_max", "share_h0", "h_mean", "c_median", "share_c_ge_0.5"] + lab.soft_cols:
                add(f"{col}: {tag}", float(p[col]), "", "paths.csv")
    rr, rc = T["routers_runs"], T["routers_conditions"]
    for scope, t, col in (("run", rr, "run"), ("condition", rc, "condition")):
        for name, g in t[t["rank"] == 1].groupby(col, sort=False):
            add(f"first rank, {scope} {name}: " + " = ".join(g.residue), float(g.B.iloc[0]), "share",
                f"routers_{scope}s.csv")
        for name, g in t[t.in_router_set].groupby(col, sort=False):
            add(f"residues in the router set, {scope} {name}", len(g), "residues", f"routers_{scope}s.csv")
    for _, p in T["hop_comparison"][T["hop_comparison"].level == "condition"].iterrows():
        for c in ["routers_weighted", "routers_hop", "routers_common", "rho_weighted_hop", "T1", "T20", "N_eff",
                  "T1_hop", "T20_hop", "N_eff_hop"]:
            add(f"{c}: {p.condition}", float(p[c]), "residues" if "routers" in c else "", "hop_comparison.csv")
    if "entry_exit" in T:
        ee = T["entry_exit"]
        for _, p in ee[(ee.level == "condition") & (ee.group == "all")].iterrows():
            add(f"{p.kind} {p['name']}: {p.condition}".replace("  ", " "), float(p.share), "share", "entry_exit.csv")
    es = T["edges_summary"]
    for _, p in es[(es.level == "condition") & (es.group == "all")].iterrows():
        for c, unit in (("edges_used", "edges"), ("edges_ge_1pct", "edges"), ("top20_part", "share"), ("mean_steps", "steps")):
            add(f"{c}: {p.condition}", float(p[c]), unit, "edges_summary.csv")
    if "condition_changes" in T:
        fc = T["condition_changes"]
        for x in ("weighted", "hop"):
            t = fc[(fc.length == x) & (fc.role == "other") & (fc.conditions_change >= 2)]
            add(f"residues with a change in two or more conditions, {x} length", len(t), "residues",
                "condition_changes.csv")
            add(f"of these, gains in two or more conditions, {x} length", int((t.conditions_gain >= 2).sum()),
                "residues", "condition_changes.csv")
            add(f"of these, losses in two or more conditions, {x} length", int((t.conditions_loss >= 2).sum()),
                "residues", "condition_changes.csv")
    for x, label in (("plain", "plain"), ("strat", "stratified")):
        for run, g in rr[rr.in_router_set].groupby("run", sort=False):
            add(f"router-set residues with p_high <= 0.05 at run level, {label} shuffle, {run}",
                int((g[f"{x}_p_high"] <= P_LEVEL).sum()), f"of {len(g)} residues", "routers_runs.csv")
    sp = T["shuffle_pairs"]
    for _, p in sp[(sp.level == "condition") & (sp.group == "all")].iterrows():
        label = "plain" if p.shuffle == "plain" else "stratified"
        for c in ("share_p_shorter_0.05", "share_p_longer_0.05", "ratio_median"):
            add(f"{c}, {label} shuffle: {p.condition}", float(p[c]), "share" if "share" in c else "ratio",
                "shuffle_pairs.csv")
    for _, p in rr[rr["rank"] == 1].iterrows():
        add(f"removal of first-ranked {p.residue}, {p.run}: mean added length", float(p.ko_mean_delta), "length",
            "routers_runs.csv")
        add(f"removal of first-ranked {p.residue}, {p.run}: pairs that lose every path", float(p.ko_lost), "share",
            "routers_runs.csv")
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------------- main

def main():
    global S
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", default="study.json", help="the study file (default: study.json in this folder)")
    ap.add_argument("--overwrite", action="store_true", help="replace the tables of an earlier call")
    ap.add_argument("--out", type=Path, help="output folder (default: the summary folder of the study file)")
    args = ap.parse_args()
    S = Study(args.config)
    source(S.path)
    if args.out:
        S.out = args.out.resolve()
    if S.out == S.results or S.results in S.out.parents:
        raise SystemExit(f"the summary folder {S.out} lies inside the folder of the package outputs {S.results}; "
                         "name another folder in the study file")
    if S.out.exists() and any(S.out.glob("*.csv")) and not args.overwrite:
        raise SystemExit(f"{rel(S.out)} holds tables; give --overwrite to replace them")
    S.out.mkdir(parents=True, exist_ok=True)

    for name in ("nodes.csv", "endpoints.csv"):
        if not (S.inputs / name).is_file():
            raise SystemExit(f"{S.inputs / name} is missing. The summary needs one node table and one endpoint table "
                             "for all runs of a study; runs with different residues are separate studies "
                             "(references/adapting.md, section 6)")
    check("V1 runs", "every run of study.json has a result folder", all((S.results / r).is_dir() for r in S.runs),
          [r for r in S.runs if not (S.results / r).is_dir()])
    if S.reference:
        check("V1 inputs", "the reference condition has two or more runs", len(S.cond_runs[S.reference]) >= 2)
    lab = Labels()
    times = window_times()
    other = other_shares(lab)
    D = Data(lab)
    R = len(S.runs)

    T = {}
    T["paths"], share_cols = paths_table(D, times)
    runs, cond, top, ends, nodes, rank, crank = router_tables(D, other)
    T["routers_runs"], T["routers_conditions"], T["routers_top"], T["end_residues"] = runs, cond, top, ends
    if len(lab.groups) > 1:
        T["routers_groups"] = groups_table(D, nodes)
    T["regions"] = regions_table(D)
    T["edges"], T["edges_summary"], crossings = edges_tables(D)
    if lab.has_region:
        T["crossings"] = crossings
        T["entry_exit"], entry, exit_ = entry_exit_table(D)
    T["routes"], T["occupancy"] = routes_tables(D)
    if S.reference and len(S.conds) > 1:
        T["condition_changes"] = condition_changes(D)
    T["hop_comparison"], oth = overlap_rows(D, other, rank, crank, T["paths"])
    if S.other:
        T["other_comparison"] = oth
    T["shuffle_pairs"] = shuffle_pairs_table(D)
    T["knockout"] = knockout_table(D)

    # V7: identities of the shares
    for r, run in enumerate(S.runs):
        n = D.npairs[r]
        inter_all = D.inter[r][:, 0, :] / n[:, 0, None]                     # share of P_w with v between the ends
        steps = D.pairs[D.pairs.run == run].groupby("window", sort=True).n.mean().to_numpy()
        check("V7 identities", f"{run}: summed edge shares = mean number of steps = 1 + summed shares of the residues "
              "between the ends, in every window", close(D.f[r][:, 0, :].sum(axis=1), steps, 1e-9) and
              close(1 + inter_all.sum(axis=1), steps, 1e-9))
        rshare = D.region[r][:, 0, :] / n[:, 0, None]
        low = np.array([[inter_all[w, m].max() if m.any() else 0.0 for m in lab.member] for w in range(D.K[r])])
        high = np.array([[inter_all[w, m].sum() for m in lab.member] for w in range(D.K[r])])
        check("V7 identities", f"{run}: a region share lies between the largest share of its residues and their sum",
              bool((rshare >= low - EPS).all() and (rshare <= high + EPS).all()))
        dom = {d: k for k, d in enumerate(lab.regions.region)}
        named = lab.regions[lab.regions.kind == "named region"]
        check("V7 identities", f"{run}: the share of a named region is at most that of its domain",
              all((rshare[:, dom[x.region]] <= rshare[:, dom[x.domain]] + EPS).all() for x in named.itertuples()))
        if len(lab.groups) > 1:                                             # B is the pair-weighted mean of b
            wsum = D.inter[r][:, 1:, :].sum(axis=1) / n[:, 0, None]
            check("V7 identities", f"{run}: B of a residue is the mean of its b(v; g), weighted by the pairs of the "
                  "groups", close(wsum[:, ~lab.end], D.Bw["weighted"][r][:, ~lab.end], 1e-12))
    if lab.has_region:
        check("V7 identities", "entry shares and exit shares each sum to 1",
              close(np.nansum(entry, axis=2)[np.isfinite(entry).any(axis=2)], 1.0 + 0 * entry[..., 0][np.isfinite(entry).any(axis=2)], 1e-12)
              and close(np.nansum(exit_, axis=2)[np.isfinite(exit_).any(axis=2)], 1.0 + 0 * exit_[..., 0][np.isfinite(exit_).any(axis=2)], 1e-12))
    soft = T["paths"][lab.soft_cols]
    check("V7 identities", "the classes of the weakest step sum to 1",
          close(soft.sum(axis=1)[soft.notna().all(axis=1)], np.ones(int(soft.notna().all(axis=1).sum())), 1e-12))
    share_tables = {"regions": ["share"], "edges": ["f", "q"], "crossings": ["u"], "entry_exit": ["share"],
                    "routes": ["share"], "routers_groups": ["b"], "end_residues": ["B", "B_hop"]}
    ok = all(((T[name][c].dropna() >= -EPS) & (T[name][c].dropna() <= 1 + EPS)).all()
             for name, cols in share_tables.items() if name in T for c in cols)
    ok &= bool(((runs[["B", "B_hop", "ko_lengthened", "ko_lost"]] >= -EPS) &
                (runs[["B", "B_hop", "ko_lengthened", "ko_lost"]] <= 1 + EPS)).all().all())
    check("V7 identities", "every share lies between 0 and 1", bool(ok))
    check("V7 identities", "knockout: lengthened + lost = B for the residues of routers_runs.csv",
          close(runs.ko_lengthened + runs.ko_lost, runs.B, 1e-12))

    # V11: the averages, a second time from the written tables
    k_of = dict(zip(S.runs, D.K))
    wcols = np.array([[row[f"B_w{w}"] if w < k_of[row.run] else np.nan for w in range(max(D.K))]
                      for _, row in runs[["run"] + [f"B_w{w}" for w in range(max(D.K))]].iterrows()], dtype=float)
    check("V11 averages", "routers_runs.csv: B is the mean of its window values",
          close(np.nanmean(wcols, axis=1), runs.B, 1e-12))
    agg = runs.groupby(["condition", "node"], sort=False)[["B", "B_hop"]].agg(["mean", "min", "max"])
    c2 = cond.set_index(["condition", "node"])
    ok = all(close(agg[(v, s)].reindex(c2.index), c2[v + suf], 1e-12) for v in ("B", "B_hop")
             for s, suf in (("mean", ""), ("min", "_run_min"), ("max", "_run_max")))
    check("V11 averages", "routers_conditions.csv: B and B_hop are the mean, smallest and largest of the run rows", ok)
    verify_levels("regions.csv", T["regions"], ["group", "region"], ["share"])
    verify_levels("edges.csv", T["edges"], ["group", "node_i", "node_j"], ["f", "q"])
    verify_levels("routes.csv", T["routes"], ["group", "route"], ["share"])
    verify_levels("occupancy.csv", T["occupancy"], ["group", "domain"], ["occupancy"])
    verify_levels("end_residues.csv", T["end_residues"], ["node"], ["B", "B_hop"])
    verify_levels("knockout.csv", T["knockout"], ["group", "node"], ["mean_delta", "lengthened", "lost"], nan=True)
    if "crossings" in T:
        verify_levels("crossings.csv", T["crossings"], ["group", "node_in", "node_out"], ["u"])
        verify_levels("entry_exit.csv", T["entry_exit"], ["group", "kind", "name"], ["share"])
    if "routers_groups" in T:
        verify_levels("routers_groups.csv", T["routers_groups"], ["group", "node"], ["b"])
    p = T["paths"]
    pw, pr, pc = (p[p.level == x] for x in ("window", "run", "condition"))
    a = pw.groupby(["run", "group"], sort=False)[share_cols].mean()
    ok = close(a.reindex(pd.MultiIndex.from_frame(pr[["run", "group"]])).to_numpy(), pr[share_cols].to_numpy(), 1e-12)
    a = pr.groupby(["condition", "group"], sort=False)[share_cols].mean()
    ok &= close(a.reindex(pd.MultiIndex.from_frame(pc[["condition", "group"]])).to_numpy(), pc[share_cols].to_numpy(),
                1e-12)
    check("V11 averages", "paths.csv: the shares of a run are the means of its windows, those of a condition the "
          "means of its runs", ok)
    if "condition_changes" in T:
        verify_changes(T["condition_changes"], runs, ends, D)
    verify_overlaps(T["hop_comparison"], oth, runs, cond)

    T["numbers"] = numbers_table(D, T, share_cols)
    T["pairs"] = D.pairs.assign(soft_class=D.pairs.soft_class.map(dict(enumerate(lab.class_names))))
    written = {}
    for name, t in T.items():
        path = S.out / f"{name}.csv"
        t.to_csv(path, index=False, float_format="%.12g")
        written[rel(path)] = {"rows": len(t), "sha256": sha256(path)}
    write_checks()
    manifest = {"created": datetime.datetime.now().isoformat(timespec="seconds"),
                "script": {"name": Path(__file__).name, "sha256": sha256(__file__)}, "study": S.cfg,
                "residues": N, "windows": dict(zip(S.runs, D.K)), "groups": lab.groups, "domains": lab.domains,
                "modules": lab.modules, "edge_classes": lab.class_names,
                "versions": {"python": sys.version.split()[0], "numpy": np.__version__, "pandas": pd.__version__,
                             "scipy": scipy.__version__},
                "checks": {"passed": sum(c["passed"] for c in CHECKS), "failed": sum(not c["passed"] for c in CHECKS)},
                "read": {rel(f): sha256(f) for f in sorted(set(READ))}, "written": written}
    (S.out / "manifest.json").write_text(json.dumps(manifest, indent=1, ensure_ascii=False) + "\n")
    print(f"{len(T)} tables, {sum(len(t) for t in T.values())} rows -> {rel(S.out)}")
    print(f"checks: {manifest['checks']['passed']} passed, {manifest['checks']['failed']} failed")
    if D.empty_group_windows:
        print(f"note: in {D.empty_group_windows} cases a target group has no pair with a path in a window; such a "
              "window is left out of the run value of that group")
    print(f"files read: {len(set(READ))}")
    del R


if __name__ == "__main__":
    main()
