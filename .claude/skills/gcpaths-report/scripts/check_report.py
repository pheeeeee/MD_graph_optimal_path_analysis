#!/usr/bin/env python
"""Independent check of the report of a gcpaths study: every cell of every table, and the numbers of the text.

    python check_report.py [--config study.json] [--numbers DIR] [--text-checks FILE]

The last link of the verification (references/verification.md, step 6). report.py wrote every table twice: as LaTeX,
and as <numbers>/<table>.csv with the cells exactly as shown. This script computes every cell again from the primary
files, with code of its own, and compares it with the cell as shown. It reads nothing under <summary>/ and none of
the *_numbers.csv files, and it uses no function of summarize.py or report.py: two computations that share code or
intermediate tables share their errors.

Reads (study.json as documented in summarize.py and report.py; paths relative to the folder of the file)
  <inputs>/nodes.csv, endpoints.csv   the residues, the sources, the targets and their groups
  the label table ("labels")          chain, class, region and region_source in place of those of nodes.csv
  <inputs>/<run>/edges.parquet        the edges of every window with their lengths
  <results>/<run>/paths, paths_hop    the stored optimal path of every pair; the fewest steps of every pair
  <results>/<run>/betweenness, betweenness_hop       router shares of the package
  <results>/<run>/shuffle, shuffle_stratified        the two shuffle tests, per residue and per pair
  <results>/<run>/knockout            the removal of every residue on a path
  the table of the other weight ("other_routers") and the window table ("windows"), if study.json names them
  <numbers>/<table>.csv               the tables as shown
Writes <numbers>/check_report.csv (check, expected, computed, passed) and prints "N checks, P passed, F failed".
Exit status 1 if a check fails. Without --numbers it also writes <tables>/check_counts.tex: the counts of this
check as LaTeX macros (\\checksall, \\checkscells, \\checkstext, \\checksfailed), so that the report states them
without anybody typing them. With --numbers (a copy of the tables, for the test of the check) nothing is written
outside that folder.

Computed again. The stored path of every pair is followed once: its length is the sum of the lengths of its edges,
its weakest step the first of its longest edges. Counted per window are the pairs with a path, the paths through
every residue, the entry module, the exit domain and the first crossing. From these counts come the router shares
with the weighted length and everything the tables derive from shares and pairs: means over windows, runs and
conditions, the ranges of the runs, medians and quantiles, ranks, router sets, classes of edges, changes against the
reference condition, rank correlations, concentration. Which rows a table has, their order, and the texts that name
a row (condition, run, residue, role) are determined here and compared as well. Shares closer than 1e-12 are equal:
in a rank, in a rank correlation, and in the order of rows, where equal values stand in the order of the nodes.

Not computed again. The shuffle tests and the removals themselves: z, p_high and p_low of a residue, p_shorter,
p_longer and the median shuffled length of a pair, the mean and the largest added length and the number of pairs
that lose every path are taken from the package as primary data; checked is how they are selected, counted, averaged
and shown. In the hop graph a pair has many shortest paths, so the router shares of the hop graph are the window
values of the package; they are averaged and ranked here. Columns copied from an input table (time and frames of a
window, the source of a region name, the router shares of the other weight) are compared with that table.

A number passes when it agrees with the cell to the last digit shown (tolerance: half a unit of the last decimal of
the text). A range is two checks, "3 of 4" two, a value with a second number in brackets one for each number, a
marked value ("45.6 +*") three: the value, the sign of the change, the star. An empty cell or "–" passes where there
is no value. The residues of a named region are compared by what the text names, not by its wording. A table the
study has nothing for must be absent, and a table it should have must be there.

Numbers of the text. Every number that a sentence or a caption quotes is typed by the author into a small Python
file (default: report/text_checks.py beside study.json), as a string exactly as it stands in the text, and compared
with a value computed from the objects below. That includes a number that also stands in a table: the table cell is
checked above, the copy in the sentence only here. The file is run with these names defined:

  chk(label, got, expected)            got must round to expected: "12.3", "1,234", "−0.45"
  chk_range(label, values, expected)   the smallest and the largest of values against "1.2–3.4"
  RUNS, CONDS, RUNS_OF, COND_OF, WINDOWS   runs, conditions, {condition: runs}, {run: condition}, {run: windows}
  NODES      one row per residue: node, label, chain, domain, region, role (source, target, other), group
  NAME       {residue as the tables print it, with or without the region in brackets: node}
  PAIRS      one row per pair with a path: run, condition, window, source, target, group, d, n, n_min, h, m, c,
             weakest (class of the weakest step), path (the residues from the source to the target), and with a
             target region: entry (module of the first residue inside), exit (domain of the residue before it),
             crossing (the two residues of the first crossing: inside, outside)
  uses_edge(a, b), passes(nodes)   Boolean columns of PAIRS: the path has the step between the residues a and b;
             the path passes through one of the residues (its ends not counted). Use them with share(...)
  claim(label, holds)   a statement that is true or false: passes only if holds is True (see below)
  share(flag, among=None)   per run, the mean over its windows of the share of the pairs with a path for which flag
             holds; flag and among are Boolean columns of PAIRS, among restricts the pairs that are counted
  B_WINDOW[run, window], B_RUN[run], B_COND[condition]   router share of every residue, an array over the nodes
  B_RANK_RUN, B_RANK_COND, B_SET_RUN, B_SET_COND         rank (NaN: not ranked) and router set (True: in the set)
  H_... and O_...   the same in the hop graph and, if the study has one, with the other weight (no O_WINDOW)
  TO_RUN[run, group], TO_COND[condition, group]          router share among the paths to one target group
  Z, P_HIGH, P_LOW  [run, "plain" or "stratified"]: shuffle test of every residue, arrays over the nodes
  TESTS      the shuffle test of every pair: run, condition, test, window, source, target, p_shorter, p_longer, ratio
  ADDED, LOST, LARGEST  [run]: removal of a residue: mean added length, share of the pairs that lose every path,
             largest added length (arrays over the nodes), and LISTED[run]: the residues the package removed
  CHANGES[condition], H_CHANGES[condition]   every other condition against the reference, weighted and hop:
             (difference of the two means, +1 gain / -1 loss / 0 by the rule of a change, whether the change is
             consistent), three arrays over the nodes
  rank(B), spearman(x, y), correlation(B, B2), concentration(B), in_common(set, set, ...)   as the tables use
             them: ranks with shared ranks, rank correlation with ties, rank correlation of two router shares
             over the residues on a path, (largest share, sum of the 20 largest, effective number), residues in
             all of several router sets
  KBT        k_B T of the block "length", or None
  NUMBERS    the folder of the tables as shown (the copy, when the check runs on a copy): read a table of your own
             from here, so that the test of the check reaches it
  EDGES[run] the edge table of a run (window, node_i, node_j, gc, the columns of the input table) with a column
             "length", the length of every edge; for statements about the graphs themselves
  ROOT, INPUTS, RESULTS   the folder of study.json, of the input tables and of the package outputs (pathlib.Path),
             for a file that the objects above do not hold (the window table, the positions, a table of your own)

Invented examples:

  chk("pairs with a path, all runs", len(PAIRS), "12,345")
  chk("median path length with ligand", PAIRS.d[PAIRS.condition == "ligand"].median(), "0.482")
  chk_range("paths through lid Asp12 in the runs without ligand (%)",
            [100 * B_RUN[r][NAME["lid Asp12"]] for r in RUNS_OF["apo"]], "12.3–45.6")
  chk("residues that share the first rank with ligand", (B_RANK_COND["ligand"] == 1).sum(), "3")
  chk("paths with the fewest steps, run apo_1 (%)", 100 * share(PAIRS.h == 0)["apo_1"], "8.0")
  chk("edges of run apo_1, all windows", len(EDGES["apo_1"]), "9,876")
  chk("checks of the inputs and outputs", len(pd.read_csv(ROOT / "results/gcpaths_check/checks.csv")), "615")

A claim with "every", "none" or "only" is a check as well, once per window, run or condition it speaks of, and
it needs an exact form: claim("every path at 10 mM passes through lid Asp12", (B == 1.0).all()), or a count. A
check such as chk(label, share, "100") is not exact: an expected value without decimals accepts everything from
99.5 to 100.5, and "0" everything below 0.5.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
import traceback
import warnings
from collections import Counter, namedtuple
from pathlib import Path

import numpy as np
import pandas as pd

EPS = 1e-12                       # shares closer than this are equal (the rule of the router ranking)
P_LEVEL = 0.05                    # level of the shuffle tests in the tables
BUSIEST = 3                       # first crossings listed per condition (paths_crossings)
EXTREMES = 6                      # removals listed per block (contacts_knockout_extremes)
END_LEAST = 0.10                  # an end residue is listed with at least this share in some condition
LARGEST = 20                      # residues in the sum T20
TESTS = {"plain": "shuffle", "stratified": "shuffle_stratified"}           # shuffle test: output folder of the package
OPTIONAL = {"paths_groups": "no target groups", "paths_entry": "no target region",      # table: absent if the study has
            "paths_crossings": "no target region", "paths_entry_own": "no target groups or no target region",
            "paths_changes": "no reference condition", "contacts_other": "no other weight",
            "app_regions": "no named regions"}

Span = namedtuple("Span", "lo hi")                        # a cell '1.2–3.4'
Of = namedtuple("Of", "count total")                      # '3 of 4'
Marked = namedtuple("Marked", "value change firm")        # '45.6 +*': value, sign of the change, star
With = namedtuple("With", "value inner")                  # '1.2 (0.034)' or '1.2 (3 of 4)'
Named = namedtuple("Named", "residues")                   # 'Ser10–Lys16, Gly20' for [(name, node), ...]

S = L = None                      # the study and its residues (set in main)
ROWS: list[dict] = []             # one row per check


# ------------------------------------------------------------------------------------------------- checks
def need(ok, message):
    """Stop: without this the primary files cannot be counted the way the tables were."""
    if not ok:
        raise SystemExit(f"check_report: {message}")


def record(label, expected, computed, passed):
    ROWS.append({"check": label, "expected": expected, "computed": computed, "passed": bool(passed)})


def chk(label, got, expected):
    """expected: a number as written ('12.3', '1,234', '−0.45'); got must round to it. '–' or an empty text stands
    for 'no value' and passes if got is NaN."""
    got, text = math.nan if got is None else float(got), str(expected).strip()
    plain = text.replace(",", "").replace("−", "-")
    try:
        decimals = len(plain.split(".")[1]) if "." in plain else 0
        ok = math.isnan(got) if text in ("", "–") else abs(got - float(plain)) <= 0.5 * 10 ** -decimals + 1e-9
    except ValueError:                                                     # the text is not a number
        ok = False
    record(label, expected, got, ok)


def same(label, got, expected):
    """A text as shown (expected) must be the text determined here (got)."""
    record(label, expected, got, got == expected)


def cell(label, want, text):
    """One cell as shown (text) against what is computed here (want): None for an empty cell, a text, a number, or
    one of the forms Span, Of, Marked, With, Named."""
    def parts(pattern, n):
        m = re.fullmatch(pattern, text)
        return m.groups(default="") if m else (text,) * n                  # not of this form: every part fails
    if want is None or isinstance(want, str):
        same(label, want or "", text)
    elif isinstance(want, Named):
        record(label, text, spans(want.residues), names_all(want.residues, text))
    elif isinstance(want, Span):
        lo, hi = parts("(–|[^–]+)–(–|[^–]+)", 2)
        chk(f"{label} (smallest)", want.lo, lo)
        chk(f"{label} (largest)", want.hi, hi)
    elif isinstance(want, Of):
        count, total = parts(r"(\S+) of (\S+)", 2)
        chk(label, want.count, count)
        chk(f"{label} (of)", want.total, total)
    elif isinstance(want, Marked):
        value, sign, star = parts(r"(\S+?)(?: ([+−]))?(\*)?", 3)
        chk(label, want.value, value)
        same(f"{label} (change)", {1: "+", -1: "−", 0: ""}[want.change], sign)
        same(f"{label} (consistent)", "*" if want.firm else "", star)
    elif isinstance(want, With):
        value, inner = parts(r"(\S+) \((.+)\)", 2)
        chk(label, want.value, value)
        cell(f"{label} (in brackets)", want.inner, inner)
    else:
        chk(label, want, text)


def spans(residues):
    """'Ser10–Lys16, Gly20' for [(name, node), ...] in the order of the nodes: residues that follow one another in
    nodes.csv as a span, the others alone."""
    runs = []
    for x in residues:
        if runs and x[1] == runs[-1][-1][1] + 1:
            runs[-1].append(x)
        else:
            runs.append([x])
    return ", ".join(x[0][0] if len(x) == 1 else f"{x[0][0]}–{x[-1][0]}" for x in runs)


def names_all(residues, text):
    """Whether a text such as 'Ser10–Lys16, Gly20' names exactly these residues: every one once, and a span only
    over residues that follow one another in nodes.csv. Upper and lower case do not count."""
    place = {x[0].casefold(): k for k, x in enumerate(residues)}
    named = []
    for item in text.split(", "):
        ends = [place.get(x.casefold()) for x in item.split("–")]
        if None in ends or len(ends) > 2 or residues[ends[-1]][1] - residues[ends[0]][1] != ends[-1] - ends[0]:
            return False                                                   # no such residue, or a span over a gap
        named += range(ends[0], ends[-1] + 1)
    return sorted(named) == list(range(len(residues)))


def chk_range(label, values, expected):
    """The smallest and the largest of values against a range as written ('1.2–3.4'): two checks."""
    cell(label, spread(values), str(expected))


def shown(name):
    """The table <numbers>/<name>.csv with its cells as text; None if there is no such file."""
    path = S.numbers / f"{name}.csv"
    if not path.is_file():
        return None
    try:
        return pd.read_csv(path, dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:                                       # a table without rows has no columns
        return pd.DataFrame()


def compare(name, rows, heads):
    """One table as shown against the rows computed here, cell by cell in the order of the table.
    rows: [(name of the row in the labels, [cell, ...]), ...]; heads: [(column, a name its head must hold), ...]."""
    t = shown(name)
    if t is None:
        record(f"{name}: the table is there", f"{name}.csv", "no such file", False)
        return
    chk(f"{name}: number of rows", len(rows), str(len(t)))
    if not rows and not len(t.columns):
        return
    if rows:
        chk(f"{name}: number of columns", len(rows[0][1]), str(len(t.columns)))
    for k, word in heads:
        head = t.columns[k] if k < len(t.columns) else ""
        record(f"{name}: the head of column {k + 1} names {word}", head, word, word.casefold() in head.casefold())
    for (row, cells), line in zip(rows, t.itertuples(index=False, name=None)):
        for head, want, text in zip(t.columns, cells, line):
            cell(f"{name}: {row}: {head}", want, text)


# ------------------------------------------------------------------------------------------------- small helpers
def quiet(reduce, values):
    """A NaN-ignoring NumPy reduction over the first axis; NaN, without a warning, where nothing has a value."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return reduce(np.array(list(values), dtype=float), axis=0)


def mean(values):
    """Mean of numbers or of arrays; what has no value (NaN) is left out."""
    return quiet(np.nanmean, values)


def spread(values):
    """The smallest and the largest of the values as a range."""
    values = list(values)
    return Span(quiet(np.nanmin, values), quiet(np.nanmax, values))


def over_runs(cond, value):
    """value(run) over the runs of a condition: their mean, and the smallest and the largest of them."""
    v = [value(r) for r in S.runs_of[cond]]
    return mean(v), spread(v)


def rank(values):
    """Rank among the residues that are not end residues and have a positive value: 1 + the number of them with a
    larger value; values within EPS are equal and share a rank. NaN: not ranked."""
    out = np.full(L.n, np.nan)
    on = np.flatnonzero(~L.end & (np.nan_to_num(values) > EPS))
    out[on] = [1 + int((values[on] > x + EPS).sum()) for x in values[on]]
    return out


def ordered(items, value, tie):
    """items by falling value; values within EPS of their neighbour are equal and stand in the order of tie; an
    item without a value comes last."""
    def falling(x):
        v = float(value(x))
        return -math.inf if math.isnan(v) else v
    items = sorted(items, key=falling, reverse=True)
    level, keyed = 0, []
    for k, x in enumerate(items):
        level += k > 0 and falling(items[k - 1]) - falling(x) > EPS
        keyed.append((level, tie(x), x))
    return [x for _, _, x in sorted(keyed, key=lambda o: o[:2])]


def mean_ranks(values):
    """Ranks from the smallest value up; values within EPS of their neighbour are equal and get the mean of their
    ranks."""
    values = np.asarray(values, dtype=float)
    order = np.argsort(values, kind="stable")
    tie = np.concatenate([[0], np.cumsum(np.diff(values[order]) > EPS)])   # number of the group of equal values
    ranks = np.empty(len(values))
    ranks[order] = (np.bincount(tie, weights=np.arange(1, len(values) + 1)) / np.bincount(tie))[tie]
    return ranks


def spearman(x, y):
    """Rank correlation: the correlation of the mean ranks. NaN if one of the two does not vary."""
    a, b = mean_ranks(x), mean_ranks(y)
    return float(np.corrcoef(a, b)[0, 1]) if np.ptp(a) > 0 and np.ptp(b) > 0 else math.nan


def slug(name):
    """A condition as part of a file name: every run of other characters than letters, digits and _ becomes _."""
    return re.sub(r"\W+", "_", str(name)).strip("_")


# ------------------------------------------------------------------------------------------------- the study
class Study:
    """study.json: the folders, the runs with their conditions, and the settings that decide what a table holds."""

    def __init__(self, config, numbers):
        path = Path(config).resolve()
        cfg = json.loads(path.read_text())
        report, length = cfg.get("report", {}), cfg.get("length", {})
        self.root = path.parent
        beside = lambda name: (self.root / name).resolve()                                             # noqa: E731
        self.inputs = beside(cfg.get("inputs", "data/gcpaths_inputs"))
        self.results = beside(cfg.get("results", "results/gcpaths"))
        self.numbers = Path(numbers).resolve() if numbers else beside(report.get("numbers", "results/report"))
        self.tables = beside(report.get("tables", "report/tables"))
        self.runs = [r["run"] for r in cfg["runs"]]
        self.cond_of = {r["run"]: str(r.get("condition", r["run"])) for r in cfg["runs"]}
        self.label = {r["run"]: str(r.get("label", r["run"])) for r in cfg["runs"]}
        self.conds = [str(c) for c in cfg.get("conditions") or dict.fromkeys(self.cond_of.values())]
        self.runs_of = {c: [r for r in self.runs if self.cond_of[r] == c] for c in self.conds}
        self.reference, self.cond_values = cfg.get("reference_condition"), cfg.get("condition_values")
        self.len_col, self.kbt = length.get("column"), length.get("kbt")
        self.class_order, self.edge_classes = cfg.get("class_order"), cfg.get("edge_classes", {})
        self.module_groups = cfg.get("module_groups", {})
        self.labels, self.windows = (beside(cfg[k]) if cfg.get(k) else None for k in ("labels", "windows"))
        self.other = beside(cfg["other_routers"]["file"]) if cfg.get("other_routers") else None
        self.top, self.min_change = int(cfg.get("top", 20)), float(cfg.get("min_change", 0.10))


class Residues:
    """nodes.csv, the label table and endpoints.csv: the residue as the tables print it, the end residues and the
    target groups, the classes of edges, the target region with its modules and exits."""

    def __init__(self):
        nodes = pd.read_csv(S.inputs / "nodes.csv", dtype=str, keep_default_na=False)
        ends = pd.read_csv(S.inputs / "endpoints.csv", dtype=str, keep_default_na=False)
        self.n = n = len(nodes)
        need(nodes.node.astype(int).tolist() == list(range(n)), "nodes.csv does not number the residues 0 to N-1")
        if S.labels:                                                       # its columns replace those of nodes.csv
            extra = pd.read_csv(S.labels, dtype=str, keep_default_na=False)
            need("node" in extra.columns and extra.node.tolist() == nodes.node.tolist(),
                 "the label table does not have one row per residue in the order of nodes.csv")
            for c in ("chain", "class", "region", "region_source"):
                if c in extra.columns:
                    nodes[c] = extra[c].to_numpy()

        def column(*names, none=""):                                       # the first of the columns that exists
            return next((nodes[c].to_numpy() for c in names if c in nodes.columns), np.full(n, none, dtype=object))
        self.domain, self.resname, self.region = nodes.domain.to_numpy(), column("resname"), column("region")
        number = column("resid", "node").tolist()
        whole = all(re.fullmatch(r"-?\d+", x) for x in number)             # else every number stays a text (100A)
        self.resid = [str(int(x)) if whole else x for x in number]
        self.chain, self.module = column("chain", "segid"), column("module")
        self.chain_of_region = column("chain", "segid", "part", none="all")
        self.source_of_name = column("region_source")
        short = [f"{d} {a[:1].upper()}{a[1:].lower()}{i}" for d, a, i in zip(self.domain, self.resname, self.resid)]
        self.label = [x + (f" ({e})" if e else "") for x, e in zip(short, self.region)]
        once = Counter(short) + Counter(x for x, e in zip(self.label, self.region) if e)
        self.name = {x: v for v, both in enumerate(zip(short, self.label)) for x in both if once[x] == 1}

        node, target = ends.node.astype(int).to_numpy(), (ends.role == "target").to_numpy()
        group = ends.group.to_numpy() if "group" in ends.columns else np.full(len(ends), "", dtype=object)
        self.sources, self.targets = np.sort(node[~target]), np.sort(node[target])
        self.end = np.isin(np.arange(n), node)
        self.group_of = dict(zip(node[target].tolist(), group[target].tolist()))
        self.groups = [g for g in dict.fromkeys(group[target].tolist()) if g]                 # the target groups
        self.role = np.where(np.isin(np.arange(n), self.sources), "source", np.where(self.end, "target", "other"))

        # classes of edges from the classes of the two residues: "inside X", "X–Y", or a name of study.json
        self.cls = column("class", "part", "domain")
        order = [str(c) for c in S.class_order or dict.fromkeys(self.cls)]
        named = {plain: name for name, members in S.edge_classes.items() for plain in members}
        self.classes, self.class_of = [], {}
        for k, a in enumerate(order):
            for b in order[k:]:
                plain = f"inside {a}" if a == b else f"{a}–{b}"
                self.class_of[a, b] = self.class_of[b, a] = named.get(plain, plain)
                if self.class_of[a, b] not in self.classes:
                    self.classes.append(self.class_of[a, b])

        # the target region (residues with a module); a path leaves the rest through a chain or through a domain
        self.inside = self.module != ""
        self.modules = sorted(set(self.module[self.inside]))
        self.module_group = {m: name for name, members in S.module_groups.items() for m in members}
        need(not self.inside.any() or (not self.inside[self.sources].any() and self.inside[self.targets].all()),
             "with a target region (column module of nodes.csv) every source must lie outside it and every target "
             "inside")
        outside = [d for d in dict.fromkeys(self.domain) if not self.inside[self.domain == d].all()]
        chains = {d: set(self.chain[self.domain == d]) for d in outside}
        whole = all(len(c) == 1 and "" not in c for c in chains.values())  # every such domain in one named chain
        by_chain = {}
        for d in outside:
            by_chain.setdefault(min(chains[d]) if whole else d, []).append(d)
        self.exits = by_chain if len(by_chain) < len(outside) else {d: [d] for d in outside}

    def table(self):
        return pd.DataFrame({"node": np.arange(self.n), "label": self.label, "chain": self.chain, "domain": self.domain,
                             "region": self.region, "role": self.role,
                             "group": [self.group_of.get(v, "") for v in range(self.n)]})


# ------------------------------------------------------------------------------------------------- counting
class Window:
    """What is counted in one window of one run (filled by Data.follow)."""

    def __init__(self, length):
        self.length = length                                               # {(i, j): length of the edge}, i < j
        self.pairs = Counter()                                             # pairs with a path: "all", and per group
        self.through = {g: np.zeros(L.n) for g in ["all"] + L.groups}      # of them, with the residue between the ends
        self.at_end = np.zeros(L.n)                                        # pairs with the residue as source or target
        self.entry, self.exit, self.cross = Counter(), Counter(), Counter()  # entry module, exit domain, first crossing
        self.own, self.own_group = Counter(), Counter()                    # per group: entry through its own module

    def share(self, group="all"):
        """Router share of every residue among the pairs of a target group or, for all targets, among the pairs
        that do not have the residue at an end. NaN where there is no such pair."""
        n = self.pairs[group] - (self.at_end if group == "all" else 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(n > 0, self.through[group] / n, np.nan)


class Shares:
    """Router shares of one length or weight: per window (where known), per run, per condition (the mean of its
    runs that have a share), with the ranks and the router sets of the runs and of the conditions."""

    def __init__(self, run, window=None):
        self.window, self.run = window, run
        self.cond = {c: mean(run[r] for r in S.runs_of[c]) for c in S.conds}
        self.rank_run, self.rank_cond = ({k: rank(v) for k, v in x.items()} for x in (run, self.cond))
        self.set_run, self.set_cond = ({k: v <= S.top for k, v in x.items()} for x in (self.rank_run, self.rank_cond))


class Data:
    """Everything that is counted from the primary files, for the tables and for the numbers of the text."""

    def __init__(self):
        self.K, self.W, rows = {}, {}, []                                  # windows of a run; counts of (run, window)
        for run in S.runs:
            rows += self.follow(run)
        self.pairs = pd.DataFrame(rows, columns=["run", "condition", "window", "source", "target", "group", "d", "n",
                                                 "n_min", "m", "c", "weakest", "path", "entry", "exit", "crossing"])
        self.pairs.insert(9, "h", self.pairs.n - self.pairs.n_min)         # extra steps

        windows = {r: range(k) for r, k in self.K.items()}
        self.B = Shares({r: np.mean([self.W[r, w].share() for w in windows[r]], axis=0) for r in S.runs},
                        {k: rec.share() for k, rec in self.W.items()})
        hop = {r: self.package_shares(r, "betweenness_hop") for r in S.runs}
        self.H = Shares({r: hop[r].mean(axis=0) for r in S.runs},
                        {(r, w): hop[r][w] for r in S.runs for w in windows[r]})
        for r in S.runs:                                                   # the count here against the package's
            mine, theirs = np.array([self.B.window[r, w] for w in windows[r]]), self.package_shares(r, "betweenness")
            gaps = np.array_equal(np.isnan(mine), np.isnan(theirs))
            chk(f"primary files: {r}: router shares counted from the stored paths against the betweenness table of "
                "the package (largest difference)", np.nanmax(np.abs(mine - theirs), initial=0.0) if gaps else math.nan,
                "0.000000000")
        self.to_run = {(r, g): mean(self.W[r, w].share(g) for w in windows[r]) for r in S.runs for g in L.groups}
        self.to_cond = {(c, g): mean(self.to_run[r, g] for r in S.runs_of[c]) for c in S.conds for g in L.groups}
        self.O = self.other_shares()
        self.read_shuffles()
        self.read_removals()

    def follow(self, run):
        """Every stored optimal path of one run, once: fills the counts of its windows and returns the rows of the
        pair table."""
        folder, key = S.results / run, ["window", "source", "target"]
        stored = pd.read_parquet(folder / "paths" / "optimal_paths.parquet")
        fewest = pd.read_parquet(folder / "paths_hop" / "optimal_paths.parquet").set_index(key).length.to_dict()
        edges = pd.read_parquet(S.inputs / run / "edges.parquet")
        lengths = edges[S.len_col].to_numpy(dtype=float) if S.len_col else -np.log(edges.gc.to_numpy(dtype=float))
        K = self.K[run] = int(stored.window.max()) + 1
        need(sorted(set(stored.window)) == sorted(set(edges.window)) == list(range(K)),
             f"{run}: the path table and the edge table do not both hold the windows 0 to {K - 1}")
        stored = stored[stored.reachable]
        need((stored.n_shortest_paths == 1).all(), f"{run}: a pair has several optimal paths; the tables follow one "
             "path per pair and hold only for unique paths")
        region, group, rows = bool(L.inside.any()), (lambda m: L.module_group.get(m, m)), []
        for w in range(K):
            e = edges.window.to_numpy() == w
            rec = self.W[run, w] = Window({(min(i, j), max(i, j)): x for i, j, x in zip(
                edges.node_i[e].tolist(), edges.node_j[e].tolist(), lengths[e].tolist())})
            now = stored[stored.window == w]
            need(len(now) > 0, f"{run}, window {w}: no pair has a path")
            for s, t, stated, path in zip(now.source.tolist(), now.target.tolist(), now.length.tolist(), now.path):
                path = tuple(int(v) for v in path)
                steps = [(a, b) if a < b else (b, a) for a, b in zip(path, path[1:])]
                need(path[0] == s and path[-1] == t and all(x in rec.length for x in steps),
                     f"{run}, window {w}, pair {s}–{t}: the stored path is not a path of the window between the two")
                lens = [rec.length[x] for x in steps]
                d = math.fsum(lens)
                need(abs(d - stated) <= 1e-9 * max(d, 1.0), f"{run}, window {w}, pair {s}–{t}: the lengths of the "
                     'steps do not add up to the length the package states (see "column" of the block "length")')
                k = max(range(len(lens)), key=lens.__getitem__)            # the weakest step: the first of the longest
                g, between = L.group_of.get(t, ""), list(path[1:-1])
                for name in ("all", g) if g else ("all",):
                    rec.pairs[name] += 1
                    rec.through[name][between] += 1
                rec.at_end[[s, t]] += 1
                entry, leaves, crossing = "", "", None
                if region:
                    j = next(i for i, v in enumerate(path) if L.inside[v])  # the first residue in the target region
                    a, b = path[j], path[j - 1]
                    rec.cross[a, b] += 1
                    rec.entry[L.module[a]] += 1
                    rec.exit[L.domain[b]] += 1
                    rec.own[g] += L.module[a] == L.module[t]
                    rec.own_group[g] += group(L.module[a]) == group(L.module[t])
                    entry, leaves, crossing = L.module[a], L.domain[b], (a, b)
                x, y = steps[k]
                rows.append((run, S.cond_of[run], w, s, t, g, d, len(steps), fewest[w, s, t], lens[k], lens[k] / d,
                             L.class_of[L.cls[x], L.cls[y]], path, entry, leaves, crossing))
        return rows

    def package_shares(self, run, folder):
        """[window, node] router shares of a betweenness table of the package."""
        t = pd.read_parquet(S.results / run / folder / "betweenness.parquet")
        t = t[t.window >= 0]
        a = np.full((self.K[run], L.n), np.nan)
        a[t.window.to_numpy(), t.node.to_numpy()] = t.betweenness.to_numpy()
        return a

    def other_shares(self):
        """Router shares with the other weight, from its table run, node, share (no row: 0)."""
        if S.other is None:
            return None
        t, run = pd.read_csv(S.other).astype({"run": str}), {}
        for r in S.runs:
            x, run[r] = t[t.run == str(r)], np.zeros(L.n)
            run[r][x.node.to_numpy(dtype=int)] = x.share.to_numpy(dtype=float)
        return Shares(run)

    def read_shuffles(self):
        """The two shuffle tests as the package wrote them: z and p-values of every residue for the run, and the
        test of every pair with a path beside the length of its path."""
        self.z, self.p_high, self.p_low, pairs = {}, {}, {}, []
        for run in S.runs:
            for test, folder in TESTS.items():
                t = pd.read_parquet(S.results / run / folder / "shuffle_residues.parquet")
                t = t[t.window == -1].set_index("node").reindex(range(L.n))
                self.z[run, test], self.p_high[run, test], self.p_low[run, test] = (
                    t[c].to_numpy() for c in ("z", "p_high", "p_low"))
                t = pd.read_parquet(S.results / run / folder / "shuffle_pairs.parquet")
                pairs.append(t[t.reachable].assign(run=run, test=test))
        key = ["run", "window", "source", "target"]
        self.tests = pd.concat(pairs, ignore_index=True).merge(self.pairs[key + ["condition", "d"]], on=key,
                                                               validate="m:1")
        need(len(self.tests) == len(TESTS) * len(self.pairs), "the shuffle tests and the path tables do not hold the "
             "same pairs with a path")
        self.tests["ratio"] = self.tests.d / self.tests.d_null_median

    def read_removals(self):
        """Removal of every residue on a path, all targets, per run and as arrays over the nodes: the mean added
        length of the package; the share of the pairs that lose every path, as the mean over the windows of the
        run; the largest added length of a pair. A window in which the residue is on no path adds 0 to each."""
        self.added, self.lost, self.largest, self.listed = {}, {}, {}, {}
        for run in S.runs:
            folder = S.results / run / "knockout"
            w = pd.read_parquet(folder / "knockout_windows.parquet")
            w = w[w.group == "all"]
            pairs = w.window.map(lambda k: self.W[run, k].pairs["all"])
            by_node = w.assign(lost=w.n_disconnected / pairs).groupby("node")
            most = by_node.max_delta.max()
            most = most.where(most.notna() | (by_node.size() == self.K[run]), 0.0)
            r = pd.read_parquet(folder / "knockout_run.parquet")
            r = r[r.group == "all"].set_index("node")
            lost = by_node.lost.sum() / self.K[run]
            for name, values in (("added", r.mean_delta), ("lost", lost), ("largest", most)):
                a = getattr(self, name)[run] = np.zeros(L.n)
                a[values.index.to_numpy()] = values.to_numpy()
            self.listed[run] = np.isin(np.arange(L.n), r.index)

    def windows(self, run, value):
        """Run value: the mean of value(counts of a window) over the windows of the run that have a value."""
        return mean(value(self.W[run, w]) for w in range(self.K[run]))

    def per_window(self, values):
        """run -> the mean over the windows of the run of the mean of values over the pairs of a window; values is
        a column of the pair table, for all pairs or for some of them."""
        by_run = values.astype(float).groupby([self.pairs.run, self.pairs.window]).mean().groupby(level=0).mean()
        return lambda run: by_run.get(run, math.nan)


# ------------------------------------------------------------------------------------------------- rows of the tables
def condition_rows(cells, ranges):
    """One row per condition, [condition] + cells(condition), and under a condition with several runs the row of
    the ranges of its runs."""
    rows = []
    for c in S.conds:
        rows.append((c, [c] + cells(c)))
        if len(S.runs_of[c]) > 1:
            rows.append((f"{c}, range of the runs", [f"range of its {len(S.runs_of[c])} runs"] + ranges(c)))
    return rows


def share_rows(picks):
    """Rows per condition of run values: picks = [(what the column is named for, run -> value), ...]."""
    return (condition_rows(lambda c: [over_runs(c, v)[0] for _, v in picks],
                           lambda c: [over_runs(c, v)[1] for _, v in picks]),
            [(k + 1, name) for k, (name, _) in enumerate(picks)])


def from_means(of_run, of_cond):
    """Rows per condition of values that come from the mean shares of the condition, of_cond(condition), with the
    smallest and the largest of of_run(run) under a condition with several runs."""
    return condition_rows(of_cond, lambda c: [spread(v) for v in zip(*(of_run(r) for r in S.runs_of[c]))]), []


def paths_length(D):
    """Pairs with a path (%), and the length of the paths: median, window medians, 5 % and 95 %; with k_B T also
    the stiffness k_B T / d at the median and at the window medians. Under a condition with several runs: the
    smallest and the largest run for the pairs with a path, for the run medians of d and for the stiffness there."""
    p, total = D.pairs, len(L.sources) * len(L.targets)
    reach = lambda r: D.windows(r, lambda rec: 100 * rec.pairs["all"] / total)                          # noqa: E731

    def cells(c):
        d = p.d[p.condition == c]
        medians = d.groupby([p.run, p.window]).median()
        row = [len(S.runs_of[c]), sum(D.K[r] for r in S.runs_of[c]), over_runs(c, reach)[0], d.median(),
               Span(medians.min(), medians.max()), Span(d.quantile(0.05), d.quantile(0.95))]
        return row + ([S.kbt / d.median(), Span(S.kbt / medians.max(), S.kbt / medians.min())] if S.kbt else [])

    def ranges(c):
        m = [p.d[p.run == r].median() for r in S.runs_of[c]]               # the median path length of every run
        stiffness = [Span(S.kbt / max(m), S.kbt / min(m)), None] if S.kbt else []
        return [None, None, over_runs(c, reach)[1], spread(m), None, None] + stiffness
    return condition_rows(cells, ranges), []


def paths_groups(D):
    """Median path length per target group, and the smallest and the largest window median."""
    rows = []
    for c in S.conds:
        x = D.pairs[D.pairs.condition == c]
        d = [x.d[x.group == g] for g in L.groups]
        medians = [v.groupby([x.run, x.window]).median() for v in d]
        rows.append((c, [c] + [v.median() for v in d]))
        rows.append((f"{c}, window medians", ["window medians"] + [Span(m.min(), m.max()) for m in medians]))
    return rows, [(k + 1, g) for k, g in enumerate(L.groups)]


def paths_steps(D):
    """Steps (median, largest), fewest steps (median), extra steps (mean), paths with the fewest steps (%), part
    of d in the weakest step (median, %), paths with at least half of d in it (%)."""
    p = D.pairs
    extra, fewest, half = D.per_window(p.h), D.per_window(100.0 * (p.h == 0)), D.per_window(100.0 * (p.c >= 0.5))

    def cells(c):
        x = p[p.condition == c]
        return [x.n.median(), x.n.max(), x.n_min.median(), over_runs(c, extra)[0], over_runs(c, fewest)[0],
                100 * x.c.median(), over_runs(c, half)[0]]
    return condition_rows(cells, lambda c: [None, None, None, over_runs(c, extra)[1], over_runs(c, fewest)[1], None,
                                            over_runs(c, half)[1]]), []


def paths_weakest(D):
    """Class of the weakest step (% of the paths), for the classes that hold the weakest step of some path."""
    p = D.pairs
    return share_rows([(k, D.per_window(100.0 * (p.weakest == k))) for k in L.classes if (p.weakest == k).any()])


def paths_entry(D):
    """Entry module of the paths, alone and by module group, and the exits that some path takes (% of the paths)."""
    def share(counts, names):
        def of_window(rec):
            return 100 * sum(getattr(rec, counts)[x] for x in names) / rec.pairs["all"]
        return lambda r: D.windows(r, of_window)
    picks = [(m, share("entry", [m])) for m in L.modules]
    picks += [(g, share("entry", members)) for g, members in S.module_groups.items()]
    exits = [(x, share("exit", domains)) for x, domains in L.exits.items()]
    return share_rows(picks + [(x, v) for x, v in exits if any(v(r) > 0 for r in S.runs)])


def paths_entry_own(D):
    """Of the paths to each target group, the share (%) that enters through the module of its target, and through
    the module group of its target."""
    def share(counts, g):
        def of_window(rec):                                                # no value where the group has no pair
            return 100 * getattr(rec, counts)[g] / rec.pairs[g] if rec.pairs[g] else math.nan
        return lambda r: D.windows(r, of_window)
    kinds = ["own"] + ["own_group"] * bool(S.module_groups)
    return share_rows([(g, share(counts, g)) for counts in kinds for g in L.groups])


def paths_crossings(D):
    """The busiest first crossings of each condition, of the contacts that some path of the condition crosses first:
    the two residues, % of the paths, the range of the runs, the windows in which the two are in contact, the median
    length of the edge there and its stiffness."""
    rows = []
    for c in S.conds:
        runs = S.runs_of[c]
        windows = [D.W[r, w] for r in runs for w in range(D.K[r])]
        used = sorted({e for rec in windows for e in rec.cross})
        share = {e: over_runs(c, lambda r, e=e: D.windows(r, lambda rec: 100 * rec.cross[e] / rec.pairs["all"]))
                 for e in used}
        for k, e in enumerate(ordered(used, lambda e: share[e][0], lambda e: e)[:BUSIEST]):
            lengths = [rec.length[min(e), max(e)] for rec in windows if (min(e), max(e)) in rec.length]
            median = np.median(lengths) if lengths else math.nan
            row = [c if k == 0 else None, L.label[e[0]], L.label[e[1]], share[e][0],
                   share[e][1] if len(runs) > 1 else None, Of(len(lengths), len(windows)), median]
            rows.append((f"{c}, crossing {k + 1}", row + ([S.kbt / median] if S.kbt else [])))
    return rows, []


def changes(D, B):
    """Every other condition against the runs of the reference condition, for every residue: the difference of the
    two means; +1 (gain) or −1 (loss) if it is at least min_change and every run of the condition lies beyond every
    reference run, else 0; and whether every window of the condition lies beyond every reference window."""
    def stack(c):
        return (np.array([B.run[r] for r in S.runs_of[c]]),
                np.array([B.window[r, w] for r in S.runs_of[c] for w in range(D.K[r])]))
    (ref_runs, ref_windows), out = stack(S.reference), {}
    for c in S.conds:
        if c != S.reference:
            runs, windows = stack(c)
            delta = B.cond[c] - B.cond[S.reference]
            gain = (delta >= S.min_change - EPS) & (runs.min(axis=0) > ref_runs.max(axis=0) + EPS)
            loss = (delta <= -S.min_change + EPS) & (runs.max(axis=0) < ref_runs.min(axis=0) - EPS)
            firm = (gain & (windows.min(axis=0) > ref_windows.max(axis=0) + EPS)) | \
                   (loss & (windows.max(axis=0) < ref_windows.min(axis=0) - EPS))
            out[c] = delta, gain.astype(int) - loss.astype(int), firm
    return out


def paths_changes(D):
    """Residues (not end residues) whose share changes against the reference condition in two or more conditions
    (in the other condition, if there is one only): gains, then losses, then one gain and one loss, each by falling
    largest difference; the shares with their marks, the rank correlation with the condition values, and whether
    the residue is listed with the hop length too."""
    ref, others = S.reference, [c for c in S.conds if c != S.reference]
    least, order = min(2, len(others)), [S.reference] + others
    weighted, hop = changes(D, D.B), changes(D, D.H)
    gains, losses = (sum((weighted[c][1] == sign).astype(int) for c in others) for sign in (1, -1))
    also = np.flatnonzero(~L.end & (sum((hop[c][1] != 0).astype(int) for c in others) >= least))
    many = "two or more conditions" if least == 2 else "the other condition"
    kinds = {f"gain in {many}": gains >= least, f"loss in {many}": (losses >= least) & (gains < least),
             "one gain and one loss": (gains < least) & (losses < least)}
    correlated = bool(S.cond_values) and all(c in S.cond_values for c in S.conds)
    rows = []
    for kind, members in kinds.items():
        listed = np.flatnonzero(members & ~L.end & (gains + losses >= least)).tolist()
        for v in ordered(listed, lambda v: max(abs(weighted[c][0][v]) for c in others), lambda v: v):
            row = [kind, L.label[v], 100 * D.B.cond[ref][v], spread(100 * D.B.run[r][v] for r in S.runs_of[ref])]
            row += [Marked(100 * D.B.cond[c][v], int(weighted[c][1][v]), bool(weighted[c][2][v])) for c in others]
            if correlated:
                row.append(spearman([S.cond_values[c] for c in order], [D.B.cond[c][v] for c in order]))
            rows.append((L.label[v], row + ["yes" if v in also else None]))
    return rows, [(2, ref)] + [(4 + k, c) for k, c in enumerate(others)]


def app_regions():
    """Every named region of a chain and domain, from the residue table: its residues, their number and the
    sources of the name."""
    regions = {}
    for v in np.flatnonzero(L.region != "").tolist():
        regions.setdefault((L.chain_of_region[v], L.domain[v], L.region[v]), []).append(v)
    rows = []
    for (chain, domain, region), members in regions.items():
        residues = Named([(f"{L.resname[v]}{L.resid[v]}", v) for v in members])
        sources = "; ".join(dict.fromkeys(L.source_of_name[v] for v in members if L.source_of_name[v]))
        rows.append((f"{chain} {domain} {region}", [chain, domain if domain != chain else None, region, residues,
                                                     len(members), sources]))
    return rows, []


def app_routers(D, c):
    """The router set of a condition in the order of rank: B (%), with several runs the range of the runs and the
    runs in whose router set the residue is; b per target group; hop graph; shuffle tests; removal; other weight."""
    runs = S.runs_of[c]
    many, rows = len(runs) > 1, []
    for v in sorted(np.flatnonzero(D.B.set_cond[c]).tolist(), key=lambda v: (D.B.rank_cond[c][v], v)):
        row = [D.B.rank_cond[c][v], L.label[v], 100 * D.B.cond[c][v]]
        if many:
            row += [spread(100 * D.B.run[r][v] for r in runs), Of(sum(D.B.set_run[r][v] for r in runs), len(runs))]
        row += [100 * D.to_cond[c, g][v] for g in L.groups] + [100 * D.H.cond[c][v], D.H.rank_cond[c][v]]
        row += [mean(D.z[r, test][v] for r in runs) for test in TESTS]
        row += [Of(sum(D.p_high[r, test][v] <= P_LEVEL for r in runs), len(runs)) if many
                else D.p_high[runs[0], test][v] for test in TESTS]
        row += [mean(D.added[r][v] for r in runs), 100 * mean(D.lost[r][v] for r in runs)]
        rows.append((L.label[v], row + ([100 * D.O.cond[c][v], D.O.rank_cond[c][v]] if D.O else [])))
    return rows, [(k + (5 if many else 3), g) for k, g in enumerate(L.groups)]


def app_windows(D):
    """Every window: time and frames from the window table; pairs with a path, number and %; median d; with k_B T
    the stiffness at the median d; median number of steps."""
    total = len(L.sources) * len(L.targets)
    times = pd.read_csv(S.windows).astype({"run": str}).set_index(["run", "window"]) if S.windows else pd.DataFrame()
    span, frames = {"t_first_ns", "t_last_ns"} <= set(times.columns), "frames" in times.columns
    rows = []
    for (run, w), x in D.pairs.groupby(["run", "window"], sort=False):
        row = [S.cond_of[run], S.label[run], w]
        row += [Span(times.t_first_ns[str(run), w], times.t_last_ns[str(run), w])] if span else []
        row += [times.frames[str(run), w]] if frames else []
        row += [len(x), 100 * len(x) / total, x.d.median()] + ([S.kbt / x.d.median()] if S.kbt else [])
        rows.append((f"{S.label[run]}, window {w}", row + [x.n.median()]))
    return rows, [(4 + span + frames, f"{total:,}")]


def app_end_residues(D):
    """Sources and targets with a router share of at least END_LEAST in some condition: the share (%) in every
    condition, with the range of the runs where a condition has several. An end residue that is an end of every
    pair with a path has no share (NaN): such a run is left out, and without any share the residue is not listed."""
    rows = []
    for v in np.flatnonzero(L.end).tolist():
        if quiet(np.nanmax, [D.B.cond[c][v] for c in S.conds]) >= END_LEAST - EPS:
            row = [L.label[v], L.role[v]]
            for c in S.conds:
                runs = S.runs_of[c]
                row += [100 * D.B.cond[c][v]] + ([spread(100 * D.B.run[r][v] for r in runs)] if len(runs) > 1 else [])
            rows.append((L.label[v], row))
    widths = [1 + (len(S.runs_of[c]) > 1) for c in S.conds]
    return rows, [(2 + sum(widths[:k]) + j, c) for k, c in enumerate(S.conds) for j in range(widths[k])]


def in_common(*sets):
    return int(np.logical_and.reduce(sets).sum())


def correlation(a, b):
    """Rank correlation of two router shares over the residues, not end residues, with a positive value in either
    of the two; no value for fewer than three residues."""
    on = ~L.end & ((a > EPS) | (b > EPS))
    return spearman(a[on], b[on]) if on.sum() > 2 else math.nan


def concentration(B):
    """Over the residues that are not end residues: the largest share, the sum of the LARGEST largest shares, and
    the effective number (sum B)^2 / sum B^2."""
    v = np.sort(B[~L.end])[::-1]
    return v[0], v[:LARGEST].sum(), (v.sum() ** 2 / (v ** 2).sum() if v.any() else math.nan)


def contacts_hop(D):
    """Weighted length against the hop graph: residues in both router sets, rank correlation, and the largest
    share (%), the sum of the largest shares and the effective number of residues with either length."""
    def values(B, H):
        (b1, b20, bn), (h1, h20, hn) = concentration(B), concentration(H)
        return [in_common(rank(B) <= S.top, rank(H) <= S.top), correlation(B, H), 100 * b1, 100 * h1, b20, h20, bn, hn]
    return from_means(lambda r: values(D.B.run[r], D.H.run[r]), lambda c: values(D.B.cond[c], D.H.cond[c]))


def contacts_shuffle_routers(D):
    """Per run, of the residues of its router set: how many have p_high of at most P_LEVEL (plain, stratified),
    the median z, and how many have p_low of at most P_LEVEL."""
    rows = []
    for r in S.runs:
        members = D.B.set_run[r]
        count = lambda p: [int((p[r, test][members] <= P_LEVEL).sum()) for test in TESTS]              # noqa: E731
        medians = [quiet(np.nanmedian, D.z[r, test][members]) for test in TESTS]
        rows.append((S.label[r], [S.cond_of[r], S.label[r], int(members.sum())] + count(D.p_high) + medians
                     + count(D.p_low)))
    return rows, []


def contacts_shuffle_common(D):
    """The residues in the router set of every condition, for each shuffle test: with several runs the mean z and
    the number of runs with p_high of at most P_LEVEL, with one run its z and its p_high."""
    rows = []
    for test in TESTS:
        for v in np.flatnonzero(np.logical_and.reduce([D.B.set_cond[c] for c in S.conds])).tolist():
            cells = []
            for runs in S.runs_of.values():
                inner = Of(sum(D.p_high[r, test][v] <= P_LEVEL for r in runs), len(runs)) if len(runs) > 1 \
                    else D.p_high[runs[0], test][v]
                cells.append(With(mean(D.z[r, test][v] for r in runs), inner))
            rows.append((f"{test}, {L.label[v]}", [f"{test.capitalize()} shuffle", L.label[v]] + cells))
    return rows, [(2 + k, c) for k, c in enumerate(S.conds)]


def contacts_shuffle_pairs(D):
    """Per shuffle test: pairs with p_longer of at most P_LEVEL and with p_shorter of at most P_LEVEL (% of the
    pairs with a path), and the median of d / median shuffled d over the pairs of a condition or of a run."""
    def one(test):
        t = D.tests[D.tests.test == test]
        longer, shorter = ((100.0 * (t[p] <= P_LEVEL)).groupby([t.run, t.window]).mean().groupby(level=0).mean().get
                           for p in ("p_longer", "p_shorter"))
        return (lambda c: [over_runs(c, longer)[0], over_runs(c, shorter)[0], t.ratio[t.condition == c].median()],
                lambda c: [over_runs(c, longer)[1], over_runs(c, shorter)[1],
                           spread(t.ratio[t.run == r].median() for r in S.runs_of[c])])
    parts = [one(test) for test in TESTS]
    return condition_rows(lambda c: [x for cells, _ in parts for x in cells(c)],
                          lambda c: [x for _, ranges in parts for x in ranges(c)]), []


def removal(D, run, v):
    """Run, residue, paths through it (%), pairs that lose every path (%), mean and largest added length."""
    return [S.label[run], L.label[v], 100 * D.B.run[run][v], 100 * D.lost[run][v], D.added[run][v],
            D.largest[run][v]]


def contacts_knockout(D):
    """Removal of the first-ranked residue or residues of every run."""
    return [(f"{S.label[r]}, {L.label[v]}", removal(D, r, v))
            for r in S.runs for v in np.flatnonzero(D.B.rank_run[r] == 1).tolist()], []


def contacts_knockout_extremes(D):
    """The removals with the largest share of pairs that lose every path, then those with the largest mean added
    length; equal values in the order of run name and node."""
    removed = [(r, v) for r in S.runs for v in np.flatnonzero(D.listed[r]).tolist()]
    lost = ordered([x for x in removed if D.lost[x[0]][x[1]] > 0], lambda x: D.lost[x[0]][x[1]], lambda x: x)
    added = ordered(removed, lambda x: D.added[x[0]][x[1]], lambda x: x)
    return [(f"{block}, {S.label[r]}, {L.label[v]}", removal(D, r, v) + [block])
            for block, part in (("pairs that lose every path", lost), ("largest mean added length", added))
            for r, v in part[:EXTREMES]], []


def contacts_other(D):
    """Router sets with the weighted length (S), with the other weight (O) and in the hop graph (H): residues in
    common, and the rank correlations of S with O and of O with H."""
    def values(B, O, H):
        s, o, h = (rank(x) <= S.top for x in (B, O, H))
        return [in_common(s, o), in_common(s, h), in_common(o, h), in_common(s, o, h), correlation(B, O),
                correlation(O, H)]
    return from_means(lambda r: values(D.B.run[r], D.O.run[r], D.H.run[r]),
                      lambda c: values(D.B.cond[c], D.O.cond[c], D.H.cond[c]))


def tables(D):
    """{table: (rows, heads)} for every table this study has something for, in the order of the report."""
    region, groups = bool(L.inside.any()), bool(L.groups)
    t = {"paths_length": paths_length(D)}
    if groups:
        t["paths_groups"] = paths_groups(D)
    t.update({"paths_steps": paths_steps(D), "paths_weakest": paths_weakest(D)})
    if region:
        t["paths_entry"] = paths_entry(D)
        if groups:
            t["paths_entry_own"] = paths_entry_own(D)
        t["paths_crossings"] = paths_crossings(D)
    if S.reference and len(S.conds) > 1:
        t["paths_changes"] = paths_changes(D)
    for table in (contacts_hop, contacts_shuffle_routers, contacts_shuffle_common, contacts_shuffle_pairs,
                  contacts_knockout, contacts_knockout_extremes):
        t[table.__name__] = table(D)
    if D.O:
        t["contacts_other"] = contacts_other(D)
    if (L.region != "").any():
        t["app_regions"] = app_regions()
    t.update({f"app_routers_{slug(c)}": app_routers(D, c) for c in S.conds})
    t.update({"app_windows": app_windows(D), "app_end_residues": app_end_residues(D)})
    return t


# ------------------------------------------------------------------------------------------------- numbers of the text
class Edges(dict):
    """run -> the edge table of the run with a column 'length' (the length of every edge); read when asked for."""

    def __missing__(self, run):
        e = pd.read_parquet(S.inputs / run / "edges.parquet")
        e["length"] = e[S.len_col].to_numpy(dtype=float) if S.len_col else -np.log(e.gc.to_numpy(dtype=float))
        self[run] = e
        return e


def text_checks(path, D):
    """Run the file with the numbers of the text; the names it can use are documented at the top of this file."""
    def share(flag, among=None):
        flag = pd.Series(flag, index=D.pairs.index)
        value = D.per_window(flag if among is None else flag[among])
        return pd.Series({r: value(r) for r in S.runs})
    def claim(label, holds):
        """A statement that is true or false ("every", "none", "only", "the same"): passes only if it holds."""
        record(f"text: {label}", "true", str(bool(holds)).lower(), bool(holds))

    def uses_edge(a, b):
        """Per pair of PAIRS: whether its path has the step between the residues a and b."""
        return D.pairs.path.map(lambda p: any({x, y} == {a, b} for x, y in zip(p, p[1:])))

    def passes(nodes):
        """Per pair of PAIRS: whether its path passes through one of the residues, its two ends not counted."""
        wanted = {int(v) for v in np.atleast_1d(nodes)}
        return D.pairs.path.map(lambda p: any(v in wanted for v in p[1:-1]))
    compared = bool(S.reference) and len(S.conds) > 1
    names = {"chk": lambda label, got, expected: chk(f"text: {label}", got, expected),
             "chk_range": lambda label, values, expected: chk_range(f"text: {label}", values, expected),
             "claim": claim, "uses_edge": uses_edge, "passes": passes, "NUMBERS": S.numbers,
             "spearman": spearman, "rank": rank, "correlation": correlation, "concentration": concentration,
             "in_common": in_common, "CHANGES": changes(D, D.B) if compared else {},
             "H_CHANGES": changes(D, D.H) if compared else {},
             "RUNS": list(S.runs), "CONDS": list(S.conds), "RUNS_OF": S.runs_of, "COND_OF": S.cond_of, "WINDOWS": D.K,
             "NODES": L.table(), "NAME": L.name, "PAIRS": D.pairs, "share": share, "TO_RUN": D.to_run,
             "TO_COND": D.to_cond, "Z": D.z, "P_HIGH": D.p_high, "P_LOW": D.p_low, "TESTS": D.tests, "ADDED": D.added,
             "LOST": D.lost, "LARGEST": D.largest, "LISTED": D.listed, "KBT": S.kbt, "np": np, "pd": pd,
             "ROOT": S.root, "INPUTS": S.inputs, "RESULTS": S.results, "EDGES": Edges(), "__file__": str(path)}
    for letter, x in (("B", D.B), ("H", D.H), ("O", D.O)):
        if x:
            names.update({f"{letter}_WINDOW": x.window, f"{letter}_RUN": x.run, f"{letter}_COND": x.cond,
                          f"{letter}_RANK_RUN": x.rank_run, f"{letter}_RANK_COND": x.rank_cond,
                          f"{letter}_SET_RUN": x.set_run, f"{letter}_SET_COND": x.set_cond})
    try:
        exec(compile(path.read_text(), str(path), "exec"), names)
    except Exception:                                                      # the checks made so far are kept
        traceback.print_exc()
        error = traceback.format_exc().strip().splitlines()[-1]
        record(f"text: {path.name} ran to its end", "no error", error, False)


# ------------------------------------------------------------------------------------------------- main
def main():
    global S, L
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", default="study.json", help="the study file (default: study.json in this folder)")
    ap.add_argument("--numbers", help='folder with the tables as shown (default: "numbers" of the block "report" of '
                    "the study file, else results/report)")
    ap.add_argument("--text-checks", help="Python file with the numbers of the text (default: report/text_checks.py "
                    "beside the study file, if there is one)")
    args = ap.parse_args()
    S = Study(args.config, args.numbers)
    need(S.numbers.is_dir(), f"no folder {S.numbers}: run report.py first, or name the folder with --numbers")
    need(S.results != S.numbers and S.results not in S.numbers.parents,
         f"{S.numbers} lies inside the folder of the package outputs; nothing is written there")
    L = Residues()
    D = Data()

    expected = tables(D)
    for name, (rows, heads) in expected.items():
        compare(name, rows, heads)
    for name, what in OPTIONAL.items():                                    # a table the study has nothing for
        if name not in expected and (S.numbers / f"{name}.csv").is_file():
            record(f"{name}: the table is absent", f"{name}.csv", f"the study has {what}", False)
    for path in sorted(S.numbers.glob("app_routers_*.csv")):
        if path.stem not in expected:
            record(f"{path.stem}: the table is absent", path.name, "not a condition of the study", False)

    text = Path(args.text_checks).resolve() if args.text_checks else S.root / "report" / "text_checks.py"
    need(text.is_file() or not args.text_checks, f"no file {text}")
    before = len(ROWS)
    if text.is_file():
        text_checks(text, D)
    if len(ROWS) == before:
        print("no number of the text was checked: " + (f"{text.name} makes no check" if text.is_file() else
                                                       "there is no report/text_checks.py beside the study file"))

    out = pd.DataFrame(ROWS, columns=["check", "expected", "computed", "passed"])
    out.to_csv(S.numbers / "check_report.csv", index=False)
    if not args.numbers and S.tables.is_dir():                 # not for a copy of the tables (the test of the check)
        typed = out.check.str.startswith("text: ")
        counts = {"checksall": len(out), "checkstext": int(typed.sum()), "checkscells": int((~typed).sum()),
                  "checksfailed": int((~out.passed).sum())}
        lines = ["% written by check_report.py: the counts of the last check of this report (all checks; numbers and",
                 "% statements of the text; cells and rows of the tables with the checks of the primary files; failed)"]
        lines += [rf"\def\{k}{{{v:,d}}}".replace(",", "{,}") for k, v in counts.items()]
        (S.tables / "check_counts.tex").write_text("\n".join(lines) + "\n")
    for part, t in out.groupby(out.check.str.split(": ", n=1).str[0], sort=False):
        print(f"{len(t):7,d} checks  {part}" + ("" if t.passed.all() else f"   {int((~t.passed).sum())} failed"))
    bad = out[~out.passed]
    if len(bad):
        print(bad.to_string(index=False, max_colwidth=None))
    print(f"{len(out)} checks, {int(out.passed.sum())} passed, {len(bad)} failed")
    sys.exit(1 if len(bad) else 0)


if __name__ == "__main__":
    main()
