#!/usr/bin/env python
"""Tables, figures and numbers of the report of a gcpaths study, for any system.

    python report.py [--config study.json] [--no-figures]

Reads the summary tables that summarize.py wrote (<summary>/*.csv and manifest.json), the input tables
(<inputs>/nodes.csv, endpoints.csv) and, for a few counts, the path tables of the package. No path is computed here.

Writes
  <tables>/<name>.tex        one tabular per table (booktabs), to be included with \\input
  <numbers>/<name>.csv       every table again, with the cells exactly as shown
  <numbers>/paths_numbers.csv, contacts_numbers.csv     every other number a text is likely to quote
  <figures>/paths_routers.pdf     (a) router share of every residue in a router set, (b) share of every region
  <figures>/paths_maps.pdf        the optimal paths of each condition on the residue positions   (needs positions)
  <figures>/contacts_scatter.pdf  router share with the weighted length against the hop graph
  <figures>/app_paths_runs.pdf, app_routers_runs.pdf   the maps of each run, drawn by the package's own tool
                                  (needs positions and the repository of the package: GCPATHS_CLONE)
  <numbers>/paths_routers_a.csv, paths_routers_b.csv, paths_maps_edges.csv, contacts_scatter.csv   the values drawn

Tables of the section on the paths: paths_length, paths_groups, paths_steps, paths_weakest, paths_entry,
paths_entry_own, paths_crossings, paths_changes. Section on contacts and weights: contacts_hop,
contacts_shuffle_routers, contacts_shuffle_common, contacts_shuffle_pairs, contacts_knockout,
contacts_knockout_extremes, contacts_other. Appendix: app_regions, app_routers_<condition>, app_windows,
app_end_residues. A table is left out when the study has nothing for it (no target groups, no target region, no
reference condition, no other weight, no named regions).

Every table and every figure is one function that returns its content; main() writes the files. A notebook can
import this module, call configure() and the same functions, and show the same tables and figures.

study.json, block "report" (all optional; see summarize.py for the rest of the file):
  "tables", "figures", "numbers"   folders; defaults report/tables, report/figures, results/report
  "positions"       a table node, x, y, z (one position per residue) for the maps
  "view"            {"left": [chains], "right": [chains]}: which chains lie left and right in the maps
  "map_right"       the same for the maps of each run, as the package tool takes it: "A,B>C,D" (target groups)
  "map_color_column"  column of nodes.csv that colours the residues in the maps of each run (default: part). With
                    more than about five values the legend of these maps is wider than the figure
  "positions_unit", "map_scale_bar"   unit of the positions (default Å) and length of the scale bar of the maps of
                    each run (default 50; 0: none, also the default when the residues are drawn as dots)
  "map_traces"      true: the residues of a chain are joined to a trace; false: residues as dots. Default: decided
                    from the positions. A trace is drawn when residues that follow each other in a chain lie as
                    close as residues in contact (90th percentiles), as in a structure and not in a schematic layout
  "names"           words of this study: {"sources": "...", "targets": "...", "inside": name of the target region,
                    "outside": name of the rest, "weight": word for the weighted length, "weakest": "weakest",
                    "inside_residue", "outside_residue": heads of the two residue columns of the first crossings
                    (default: "<inside> residue", "<outside> residue")}
  "length_decimals" decimals of a path length (default 3)
  "tex"             {text: LaTeX} replacements made before the standard ones (Greek letters, dashes, percent)
  "chain_colors"    {chain: colour} for the maps
  "chain_order", "domain_order"   order of the chains and of the domains in the matrix figure (default: nodes.csv)
The unit of a length, k_B T and the unit of a stiffness come from the block "length".
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import matplotlib
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

P_LEVEL = 0.05
INK, INK2, INK3 = "#0b0b0b", "#52514e", "#898781"
FS = 7
SEQ_BLUE = ["#ffffff", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
CMAP = LinearSegmentedColormap.from_list("seq_blue", SEQ_BLUE)
PALETTE = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#7a5cc9", "#00a3b4", "#a8553a",
           "#6b7280", "#c2185b", "#5d8a00"]
RC = {"font.family": "DejaVu Sans", "pdf.fonttype": 42, "figure.dpi": 150, "savefig.dpi": 300}
ROW_IN = 0.118                   # inches per matrix row
REGION_MIN = 0.01                # named regions with less than 1 % of the paths in every condition are left out
MAP_MIN = 0.01                   # edges with at least 1 % of the paths are drawn
LW_PER_PCT = 0.06                # line width in pt per percentage point of the paths
MAP_PAD = 3.0                    # free space left and right of the structure in a map panel
GREEK = {"α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "ε": "varepsilon", "ζ": "zeta", "η": "eta",
         "θ": "theta", "ι": "iota", "κ": "kappa", "λ": "lambda", "μ": "mu", "ν": "nu", "ξ": "xi", "π": "pi",
         "ρ": "rho", "σ": "sigma", "τ": "tau", "φ": "varphi", "χ": "chi", "ψ": "psi", "ω": "omega",
         "Γ": "Gamma", "Δ": "Delta", "Σ": "Sigma", "Ω": "Omega"}
PLAIN = (("′", "$'$"), ("–", "--"), ("−", "$-$"), ("%", r"\%"), ("≤", r"$\le$"), ("≥", r"$\ge$"), ("∩", r"$\cap$"),
         ("Å", r"\AA{}"), ("²", "$^2$"), ("&", r"\&"), ("#", r"\#"), ("_", r"\_"))

S = None                                                                   # the study (set by configure)
NUMBERS: list[dict] = []


class Study:
    """study.json, the manifest of the summary tables, and the words and units of this study."""

    def __init__(self, path):
        path = Path(path).resolve()
        cfg = json.loads(path.read_text())
        rep = cfg.get("report", {})
        self.root = path.parent
        folder = lambda block, key, default: (self.root / block.get(key, default)).resolve()             # noqa: E731
        self.inputs = folder(cfg, "inputs", "data/gcpaths_inputs")
        self.results = folder(cfg, "results", "results/gcpaths")
        self.summary = folder(cfg, "summary", "results/gcpaths_summary")
        self.tables, self.figures = folder(rep, "tables", "report/tables"), folder(rep, "figures", "report/figures")
        self.numbers = folder(rep, "numbers", "results/report")
        self.runs = [r["run"] for r in cfg["runs"]]
        self.cond_of = {r["run"]: str(r.get("condition", r["run"])) for r in cfg["runs"]}
        self.label = {r["run"]: str(r.get("label", r["run"])) for r in cfg["runs"]}
        self.conds = [str(c) for c in cfg.get("conditions") or dict.fromkeys(self.cond_of.values())]
        self.cond_runs = {c: [r for r in self.runs if self.cond_of[r] == c] for c in self.conds}
        self.reference = cfg.get("reference_condition")
        self.cond_values = cfg.get("condition_values")
        length = cfg.get("length", {})
        self.unit, self.kbt, self.kunit = length.get("unit", ""), length.get("kbt"), length.get("stiffness_unit", "")
        self.module_groups = cfg.get("module_groups", {})
        self.other = cfg.get("other_routers")
        self.labels = (self.root / cfg["labels"]).resolve() if cfg.get("labels") else None
        self.top = int(cfg.get("top", 20))
        names = rep.get("names", {})
        self.sources, self.targets = names.get("sources", "sources"), names.get("targets", "targets")
        self.inside, self.outside = names.get("inside", "the target region"), names.get("outside", "the rest")
        self.inside_residue = names.get("inside_residue") or (
            f"{names['inside']} residue" if "inside" in names else "Residue in the target region")
        self.outside_residue = names.get("outside_residue") or (
            f"{names['outside']} residue" if "outside" in names else "Residue outside it")
        self.weight, self.weakest = names.get("weight", "weighted"), names.get("weakest", "weakest")
        self.nd = int(rep.get("length_decimals", 3))
        self.tex = rep.get("tex", {})
        self.positions = (self.root / rep["positions"]).resolve() if rep.get("positions") else None
        self.view, self.chain_colors = rep.get("view"), rep.get("chain_colors", {})
        self.rep = rep
        m = json.loads((self.summary / "manifest.json").read_text())
        self.k_of = m["windows"]                                            # windows of every run
        self.groups, self.domains, self.modules = m["groups"], m["domains"], m["modules"]
        self.classes = m["edge_classes"]
        self.multi = [c for c in self.conds if len(self.cond_runs[c]) > 1]  # conditions with a spread between runs

    def cfg_order(self, key):
        """An optional order of the block "report": "chain_order" or "domain_order"."""
        return self.rep.get(key)

    def range_row(self, cond):
        return f"range of its {len(self.cond_runs[cond])} runs"

    def windows(self, cond):
        return sum(self.k_of[r] for r in self.cond_runs[cond])


def node_table():
    """nodes.csv with the label columns of the label table, if the study has one, in place of its own."""
    nodes = pd.read_csv(S.inputs / "nodes.csv", keep_default_na=False, dtype=str)
    if S.labels is not None:
        extra = pd.read_csv(S.labels, keep_default_na=False, dtype=str)
        for c in ("node_id", "chain", "class", "region", "region_source"):
            if c in extra.columns:
                nodes[c] = extra[c].to_numpy()
    return nodes


def chain_of(nodes):
    """The chain of every residue: the column chain, else segid, else part, else one chain for all."""
    col = next((c for c in ("chain", "segid", "part") if c in nodes.columns), None)
    return nodes[col].astype(str) if col else pd.Series("all", index=nodes.index)


def configure(config="study.json"):
    """Read the study; call this first, also from a notebook."""
    global S
    S = Study(config)
    return S


# ------------------------------------------------------------------------------------------------- helpers
def slug(name):
    return re.sub(r"\W+", "_", str(name)).strip("_")


def read(name):
    """A summary table; an empty label (no chain name, no residue type, no named region) stays an empty text."""
    t = pd.read_csv(S.summary / f"{name}.csv", keep_default_na=False, na_values=[""], low_memory=False)
    for col in ("chain", "resname", "node_id", "region", "element"):
        if col in t.columns:
            t[col] = t[col].fillna("").astype(str)
    return t


def load():
    """The summary tables that exist for this study."""
    names = ["paths", "routers_runs", "routers_conditions", "routers_top", "routers_groups", "end_residues", "regions",
             "edges", "edges_summary", "entry_exit", "crossings", "routes", "condition_changes", "knockout",
             "hop_comparison", "other_comparison", "shuffle_pairs"]
    return {n: read(n) for n in names if (S.summary / f"{n}.csv").is_file()}


def number(section, name, value, unit, source):
    """A number that a text can quote; they go to <numbers>/<section>_numbers.csv."""
    NUMBERS.append({"section": section, "name": name, "value": value, "unit": unit, "source": source})
    return value


def pc(x, nd=1):
    return "–" if pd.isna(x) else f"{100 * x:.{nd}f}"


def num(x, nd=2):
    """A number with nd decimals; a negative number with a minus sign, and no negative zero."""
    if pd.isna(x):
        return "–"
    s = f"{abs(x):,.{nd}f}"
    return ("−" if x < 0 and float(s.replace(",", "")) != 0 else "") + s


def span(lo, hi, f=pc, **kw):
    return f"{f(lo, **kw)}–{f(hi, **kw)}"


def stiff(x):
    """A stiffness: whole numbers, one decimal below 10."""
    return "–" if pd.isna(x) else (f"{x:,.0f}" if x >= 10 else f"{x:.1f}")


def tex(s):
    """A plain cell as LaTeX: the replacements of the study first, then Greek letters, dashes, percent signs,
    special characters, and 1,234 as 1{,}234."""
    s, kept = str(s), []
    for a, b in S.tex.items():                                             # keep them out of the standard rules
        while a in s:
            s = s.replace(a, f"{len(kept)}", 1)
            kept.append(b)
    for a, b in PLAIN:
        s = s.replace(a, b)
    s = re.sub("[" + "".join(GREEK) + "]+", lambda m: "$" + "".join("\\" + GREEK[c] for c in m.group()) + "$", s)
    s = re.sub(r"(?<=\d),(?=\d{3})", "{,}", s)
    return re.sub("(\\d+)", lambda m: kept[int(m.group(1))], s)


def cap(s):
    return s[:1].upper() + s[1:]


def cap_class(name):
    """A class of edges as a column head: 'inside X' becomes 'Inside X'; a name such as 'lid–core' stays as it is."""
    return cap(name) if name.startswith("inside ") else name


def unit(u):
    return f" ({u})" if u else ""


@dataclass
class Table:
    """A table of the report: the LaTeX rows of <tables>/<name>.tex and the same cells as a frame."""
    name: str
    spec: str
    head: list
    rows: list
    frame: pd.DataFrame


def write_table(t):
    """<tables>/<name>.tex, and <numbers>/<name>.csv with the cells as shown."""
    lines = [rf"\begin{{tabular}}{{{t.spec}}}", r"\toprule", *t.head, r"\midrule", *t.rows, r"\bottomrule", r"\end{tabular}"]
    (S.tables / f"{t.name}.tex").write_text(f"% generated by {Path(__file__).name}; do not edit\n" + "\n".join(lines) + "\n")
    t.frame.to_csv(S.numbers / f"{t.name}.csv", index=False)


def head_rows(cols):
    """Header rows from [(group, label), ...] in LaTeX: neighbouring columns with the same group get one spanning
    cell with a rule under it; a group of one column is printed above its label."""
    top, rules, k = [], [], 0
    while k < len(cols):
        g, n = cols[k][0], 1
        while g and k + n < len(cols) and cols[k + n][0] == g:
            n += 1
        if g and n > 1:
            top.append(rf"\multicolumn{{{n}}}{{c}}{{{g}}}")
            rules.append(rf"\cmidrule(lr){{{k + 1}-{k + n}}}")
        else:
            top.append(g)
        k += n
    bottom = " & ".join(c[1] for c in cols) + r" \\"
    if not any(top):
        return [bottom]
    return [" & ".join(top) + r" \\"] + (["".join(rules)] if rules else []) + [bottom]


def rows_of(frame, indent=()):
    """LaTeX rows of a frame of plain cells; rows whose first cell is in indent are set in from the left."""
    out = []
    for row in frame.itertuples(index=False):
        cells = [tex(x) for x in row]
        if row[0] in indent:
            cells[0] = r"\quad " + cells[0]
        out.append(" & ".join(cells) + r" \\")
    return out


def blank_repeats(frame, col=0):
    """LaTeX rows of a frame in which a first cell that repeats the row above is left empty."""
    out, last = [], None
    for row in frame.itertuples(index=False):
        cells = [tex(x) for x in row]
        if row[col] == last:
            cells[col] = ""
        last = row[col]
        out.append(" & ".join(cells) + r" \\")
    return out


def range_rows():
    return tuple(S.range_row(c) for c in S.multi)


def condition_frame(t, columns):
    """One row per condition from the condition rows t (index: condition), and under every condition with several
    runs the smallest and the largest of its runs. columns: {header: (column of t, format, has a run range)}."""
    rows = []
    for c in S.conds:
        r = t.loc[c]
        rows.append({"Condition": c, **{h: f(r[col]) for h, (col, f, _) in columns.items()}})
        if c in S.multi:
            rows.append({"Condition": S.range_row(c),
                         **{h: (f"{f(r[col + '_run_min'])}–{f(r[col + '_run_max'])}" if ranged else "")
                            for h, (col, f, ranged) in columns.items()}})
    return pd.DataFrame(rows)


def with_run_range(t, columns, fmt):
    """The same from a table with condition rows and run rows: the range is taken from the run rows."""
    cond = t[t.level == "condition"].set_index("condition")
    rows = []
    for c in S.conds:
        rows.append({"Condition": c, **{h: fmt[h](cond.loc[c, col]) for h, col in columns.items()}})
        if c in S.multi:
            runs = t[(t.level == "run") & (t.condition == c)]
            rows.append({"Condition": S.range_row(c),
                         **{h: f"{fmt[h](runs[col].min())}–{fmt[h](runs[col].max())}" for h, col in columns.items()}})
    return pd.DataFrame(rows)


def short_region(element):
    """Abbreviated region name of the figures ('' where the residue has no named region)."""
    e = "" if pd.isna(element) else str(element)
    if e == "connecting peptide":
        return "CP"
    if e.startswith("helix") and len(e.split()) > 1:
        return "hlx " + e.split()[1]
    return e.replace(" loop", " lp").replace(" strand", " str")


def run_order(t):
    return t.sort_values("run", key=lambda s: s.map(S.runs.index), kind="stable")


# ------------------------------------------------------------------------------------- the paths: tables
def length_table(D):
    """Length of the optimal paths per condition, all targets (paths_length)."""
    p = D["paths"]
    t = p[(p.level == "condition") & (p.group == "all")].set_index("condition")
    u, ku = unit(S.unit), unit(S.kunit)
    rows = []
    for c in S.conds:
        r = t.loc[c]
        row = {"Condition": c, "Runs": len(S.cond_runs[c]), "Windows": S.windows(c),
               "Pairs with a path (%)": pc(r.share_with_path), f"Median d{u}": num(r.d_median, S.nd),
               f"Window medians of d{u}": span(r.d_window_median_min, r.d_window_median_max, num, nd=S.nd),
               f"5 %–95 % of d{u}": span(r.d_q05, r.d_q95, num, nd=max(S.nd - 1, 0))}
        if S.kbt:
            row[f"K at the median d{ku}"] = stiff(r.K_d_median)
            row[f"K at the window medians{ku}"] = span(r.K_d_window_median_max, r.K_d_window_median_min, stiff)
        rows.append(row)
        if c in S.multi:                                       # the smallest and the largest of its runs
            m = p[(p.level == "run") & (p.group == "all") & p.run.isin(S.cond_runs[c])].d_median
            wide = {**{k: "" for k in row}, "Condition": S.range_row(c),
                    "Pairs with a path (%)": span(r.share_with_path_run_min, r.share_with_path_run_max),
                    f"Median d{u}": span(m.min(), m.max(), num, nd=S.nd)}
            if S.kbt:
                wide[f"K at the median d{ku}"] = span(S.kbt / m.max(), S.kbt / m.min(), stiff)
            rows.append(wide)
    f = pd.DataFrame(rows)
    d = rf"Path length $d${tex(u)}"
    cols = [("", "Condition"), ("", "Runs"), ("", "Windows"), ("Pairs with", r"a path (\%)"), (d, "Median"),
            (d, "Window medians"), (d, r"5\,\%--95\,\%")]
    if S.kbt:
        k = rf"Path stiffness $K${tex(ku)} at the"
        cols += [(k, "median $d$"), (k, "window medians")]
    return Table("paths_length", "l" + "r" * (len(cols) - 1), head_rows(cols), rows_of(f, indent=range_rows()), f)


def groups_table(D):
    """Median path length per condition and target group (paths_groups)."""
    p = D["paths"]
    t = p[(p.level == "condition") & (p.group != "all")]
    G = S.groups[1:]
    rows = []
    for c in S.conds:
        r = t[t.condition == c].set_index("group")
        rows.append({"Condition": c, **{g: num(r.d_median[g], S.nd) for g in G}})
        rows.append({"Condition": "window medians",
                     **{g: span(r.d_window_median_min[g], r.d_window_median_max[g], num, nd=S.nd) for g in G}})
    f = pd.DataFrame(rows)
    top = rf"Median path length $d${tex(unit(S.unit))} of the paths that end in"
    cols = [("", "Condition")] + [(top, tex(g)) for g in G]
    return Table("paths_groups", "l" + "r" * len(G), head_rows(cols), rows_of(f, indent=("window medians",)), f)


def steps_table(D):
    """Steps of the optimal paths and their weakest step (paths_steps)."""
    p = D["paths"]
    t = p[(p.level == "condition") & (p.group == "all")].set_index("condition")
    i0, f1, w = (lambda x: num(x, 0)), (lambda x: num(x, 1)), cap(S.weakest)
    f = condition_frame(t, {"Steps, median": ("n_median", i0, False), "Steps, largest": ("n_max", i0, False),
                            "Fewest steps, median": ("n_min_median", i0, False),
                            "Extra steps, mean": ("h_mean", f1, True),
                            "Paths with the fewest steps (%)": ("share_h0", pc, True),
                            f"{w} step: median part of d (%)": ("c_median", pc, False),
                            f"{w} step: at least half of d (% of paths)": ("share_c_ge_0.5", pc, True)})
    cols = [("", "Condition"), ("Steps", "Median"), ("Steps", "Largest"), ("Fewest steps,", "median"),
            ("Extra steps,", "mean"), ("Paths with the", r"fewest steps (\%)"), (f"{w} step", r"Median $c$ (\%)"),
            (f"{w} step", r"$c \ge 0.5$ (\%)")]
    return Table("paths_steps", "lrrrrrrr", head_rows(cols), rows_of(f, indent=range_rows()), f)


def weakest_table(D):
    """Where the weakest step of a path lies: share of the paths per class of edge (paths_weakest). Classes that
    hold the weakest step of no path in any run are left out."""
    p = D["paths"]
    t = p[(p.level == "condition") & (p.group == "all")].set_index("condition")
    runs = p[(p.level == "run") & (p.group == "all")]
    used = {name: "soft_" + slug(name) for name in S.classes if (runs["soft_" + slug(name)] > 0).any()}
    f = condition_frame(t, {cap_class(name): (col, pc, True) for name, col in used.items()})
    top = rf"{cap(S.weakest)} step of the path (\% of the paths)"
    cols = [("", "Condition")] + [(top, tex(cap_class(name))) for name in used]
    return Table("paths_weakest", "l" + "r" * len(used), head_rows(cols), rows_of(f, indent=range_rows()), f)


def entry_frame(e, picks):
    """Rows per condition, with a range row under a condition with several runs. picks: {header: (kind, name, group)}."""
    def one(kind, name, group):
        return e[(e.kind == kind) & (e["name"] == name) & (e.group == group)].set_index("condition")
    cols = {h: one(*k) for h, k in picks.items()}
    rows = []
    for c in S.conds:
        rows.append({"Condition": c, **{h: pc(t.share[c]) for h, t in cols.items()}})
        if c in S.multi:
            rows.append({"Condition": S.range_row(c),
                         **{h: span(t.share_run_min[c], t.share_run_max[c]) for h, t in cols.items()}})
    return pd.DataFrame(rows)


def entry_table(D):
    """Entry into the target region and exit from the rest, per condition (paths_entry)."""
    e = D["entry_exit"].fillna({"name": ""})
    e = e[e.level == "condition"]
    exits = "exit chain" if (e.kind == "exit chain").any() else "exit domain"
    picks = {f"Entry: {m}": ("entry module", m, "all") for m in S.modules}
    picks.update({f"Entry: {g}": ("entry module group", g, "all") for g in S.module_groups})
    used = e[(e.kind == exits) & (e.group == "all")].groupby("name", sort=False).share_run_max.max()
    picks.update({f"Exit: {x}": (exits, x, "all") for x in used.index[used > 0]})        # exits that some path takes
    f = entry_frame(e, picks)
    cols = [("", "Condition")] + [(rf"Entry into {tex(S.inside)} through (\% of the paths)" if h.startswith("Entry")
                                   else rf"Exit from {tex(S.outside)} through (\%)", tex(h.split(": ", 1)[1])) for h in picks]
    return Table("paths_entry", "l" + "r" * len(picks), head_rows(cols), rows_of(f, indent=range_rows()), f)


def entry_own_table(D):
    """Of the paths to each target group, the share that enters through the module of its target, and through the
    module group of its target if the study has module groups (paths_entry_own)."""
    e = D["entry_exit"].fillna({"name": ""})
    e = e[e.level == "condition"]
    kinds = [("entry through the module of the target", "Own module")]
    if S.module_groups:
        kinds.append(("entry through the module group of the target", "Own module group"))
    G = S.groups[1:]
    picks = {f"{label}: {g}": (kind, "", g) for kind, label in kinds for g in G}
    f = entry_frame(e, picks)
    cols = [("", "Condition")] + [(rf"{label} (\% of the paths to the group)", tex(g)) for _, label in kinds for g in G]
    return Table("paths_entry_own", "l" + "r" * len(picks), head_rows(cols), rows_of(f, indent=range_rows()), f)


def crossings_table(D, n=3):
    """The n busiest first crossings of each condition (paths_crossings)."""
    c = D["crossings"]
    c = c[(c.level == "condition") & (c.group == "all")]
    a, b, u = S.inside_residue, S.outside_residue, unit(S.unit)
    rows = []
    for cond in S.conds:
        t = c[(c.condition == cond) & (c.u > 0)].sort_values(["u", "node_in"], ascending=[False, True]).head(n)
        for k, r in enumerate(t.itertuples()):
            row = {"Condition": cond if k == 0 else "", a: r.residue_in, b: r.residue_out, "Paths (%)": pc(r.u),
                   "Range of the runs (%)": span(r.u_run_min, r.u_run_max) if cond in S.multi else "",
                   "Edge in windows": f"{int(r.windows_edge)} of {S.windows(cond)}",
                   f"Median length{u}": num(r.len_median, S.nd)}
            if S.kbt:
                row[f"Stiffness{unit(S.kunit)}"] = stiff(S.kbt / r.len_median)
            rows.append(row)
    f = pd.DataFrame(rows)
    cols = [("", tex(a)), ("", tex(b)), ("Paths", r"(\%)"), ("Range of the", r"runs (\%)"), ("Edge in", "windows"),
            ("Median length", tex(S.unit))] + ([("Stiffness", tex(S.kunit))] if S.kbt else [])
    body = []
    for k, row in enumerate(f.itertuples(index=False)):
        if row[0]:                                             # a new condition: its name on a line of its own
            body += ([r"\addlinespace"] if k else []) + [rf"\multicolumn{{{len(cols)}}}{{l}}{{\emph{{{tex(row[0])}}}}} \\"]
        body.append(r"\quad " + " & ".join(tex(x) for x in row[1:]) + r" \\")
    return Table("paths_crossings", "ll" + "r" * (len(cols) - 2), head_rows(cols), body, f)


def least_conditions():
    """In how many conditions a share has to change for a residue to be listed: two, or one if there is only one."""
    return min(2, len(S.conds) - 1)


def changes_table(D):
    """Residues whose router share differs from the reference condition in two or more conditions, weighted length
    (paths_changes)."""
    fc, ref, least = D["condition_changes"], S.reference, least_conditions()
    others = [c for c in S.conds if c != ref]
    hop = set(fc[(fc.length == "hop") & (fc.role == "other") & (fc.conditions_change >= least)].node)
    s = fc[(fc.length == "weighted") & (fc.role == "other") & (fc.conditions_change >= least)].copy()
    s["largest"] = s[[f"delta_{slug(c)}" for c in others]].abs().max(axis=1)
    many = "two or more conditions" if least == 2 else "the other condition"
    kinds = (f"gain in {many}", f"loss in {many}", "one gain and one loss")
    s["kind"] = np.where(s.conditions_gain >= least, kinds[0], np.where(s.conditions_loss >= least, kinds[1], kinds[2]))
    has_rho = "rho" in s.columns
    ncol = 3 + len(others) + has_rho + 1
    rows, body = [], []
    for k in kinds:
        g = s[s.kind == k].sort_values(["largest", "node"], ascending=[False, True])
        if g.empty:
            continue
        if body:
            body.append(r"\addlinespace")
        body.append(rf"\multicolumn{{{ncol}}}{{l}}{{\emph{{{cap(k)}}}}} \\")
        for r in g.itertuples():
            row = {"Group": k, "Residue": r.residue, f"{ref} (%)": pc(r.b_ref),
                   "Range of the runs (%)": span(r.ref_run_min, r.ref_run_max)}
            cells = [tex(r.residue), pc(r.b_ref), tex(span(r.ref_run_min, r.ref_run_max))]
            for c in others:
                tag = slug(c)
                v, change, cons = pc(getattr(r, f"b_{tag}")), getattr(r, f"change_{tag}"), getattr(r, f"consistent_{tag}")
                row[f"{c} (%)"] = v + {1: " +", -1: " −", 0: ""}[int(change)] + ("*" if cons else "")
                cells.append((rf"\textbf{{{v}}}" if change else v) + ("$^*$" if cons else ""))
            if has_rho:
                row["ρ"] = num(r.rho, 2)
                cells.append("--" if pd.isna(r.rho) else f"${r.rho:+.2f}$")
            row["Also with the hop length"] = "yes" if r.node in hop else ""
            cells.append(r"$\dagger$" if r.node in hop else "")
            rows.append(row)
            body.append(r"\quad " + " & ".join(cells) + r" \\")
    f = pd.DataFrame(rows)
    cols = [("", "Residue"), (rf"{tex(ref)} (\%)", "Mean"), (rf"{tex(ref)} (\%)", "Range of the runs")] + \
           [(r"Other condition (\%)", tex(c)) for c in others] + ([("", r"$\rho$")] if has_rho else []) + [("", "Hop")]
    return Table("paths_changes", "l" + "r" * (ncol - 2) + "c", head_rows(cols), body, f)


# ------------------------------------------------------------------------------------- the appendix: tables
def residue_runs(rows):
    """'Ser10–Lys16' for residues that follow each other in nodes.csv, comma-separated otherwise
    (rows: node, resid, resname, sorted by node)."""
    out, run = [], [rows[0]]
    for r in rows[1:]:
        if r[0] == run[-1][0] + 1:
            run.append(r)
        else:
            out.append(run)
            run = [r]
    out.append(run)
    name = lambda r: f"{str(r[2]).title()}{r[1]}"                                                     # noqa: E731
    return ", ".join(name(x[0]) if len(x) == 1 else f"{name(x[0])}–{name(x[-1])}" for x in out)


def regions_table():
    """Every named region with its residues and the source of its name (app_regions). The source is the column
    region_source of the label table or of nodes.csv; give it for every named residue."""
    nodes = node_table()
    if "region" not in nodes.columns or not (nodes.region != "").any():
        return None
    reg = nodes[nodes.region != ""].copy()
    reg["node"] = reg.node.astype(int)
    for c in ("resid", "resname"):
        if c not in reg.columns:
            reg[c] = reg.node if c == "resid" else ""
    chain = chain_of(reg)
    src = reg["region_source"] if "region_source" in reg.columns else pd.Series("", index=reg.index)
    rows = []
    for (c, dom, el), g in reg.assign(chain=chain, source=src).groupby(["chain", "domain", "region"], sort=False):
        g = g.sort_values("node")
        rows.append({"Chain": c, "Domain": dom if dom != c else "", "Region": el,
                     "Residues": residue_runs(list(zip(g.node, g.resid, g.resname))), "Number": len(g),
                     "Source": "; ".join(dict.fromkeys(x for x in g.source if x))})
    out = pd.DataFrame(rows)
    body, last = [], None
    for r in out.itertuples(index=False):
        if last is not None and r.Chain != last:
            body.append(r"\midrule")
        body.append(" & ".join([tex(r.Chain) if r.Chain != last else "", tex(r.Domain), tex(r.Region), tex(r.Residues),
                                str(r.Number), tex(r.Source)]) + r" \\")
        last = r.Chain
    return Table("app_regions", "llllrl", [r"Chain & Domain & Region & Residues & Number & Source \\"], body, out)


def rank_table(D, cond):
    """The router set of one condition in rank order (app_routers_<condition>)."""
    rc, ko, rr = D["routers_conditions"], D["knockout"], D["routers_runs"]
    t = rc[(rc.condition == cond) & rc.in_router_set].sort_values(["rank", "node"])
    G = S.groups[1:]
    if G:
        rg = D["routers_groups"]
        g = rg[(rg.level == "condition") & (rg.condition == cond)].pivot(index="node", columns="group", values="b")
    k = ko[(ko.level == "condition") & (ko.condition == cond) & (ko.group == "all")].set_index("node")
    one = rr[rr.condition == cond].set_index("node")           # the single run of a condition: its p-values
    rank = lambda x: "–" if pd.isna(x) else f"{x:.0f}"                                                # noqa: E731
    many, u = cond in S.multi, unit(S.unit)
    rows = []
    for _, r in t.iterrows():
        row = {"Rank": f"{r['rank']:.0f}", "Residue": r.residue, "B (%)": pc(r.B)}
        if many:
            row["Range of the runs (%)"] = span(r.B_run_min, r.B_run_max)
            row["Runs"] = f"{r.runs_in_router_set} of {r.runs}"
        row.update({f"To {x} (%)": pc(g.loc[r.node, x]) for x in G})
        row.update({"Hop B (%)": pc(r.B_hop), "Hop rank": rank(r.rank_hop),
                    "z, plain": num(r.plain_z_mean, 1), "z, stratified": num(r.strat_z_mean, 1)})
        if many:                                               # in how many of the runs p_high is 0.05 or less
            row.update({"p ≤ 0.05, plain": f"{r['plain_runs_p_high_0.05']} of {r.runs}",
                        "p ≤ 0.05, stratified": f"{r['strat_runs_p_high_0.05']} of {r.runs}"})
        else:
            row.update({"p, plain": f"{one.plain_p_high[r.node]:.3f}", "p, stratified": f"{one.strat_p_high[r.node]:.3f}"})
        row.update({f"Removal: mean Δ{u}": num(k.mean_delta[r.node], S.nd), "Removal: lost (%)": pc(k.lost[r.node], 2)})
        if S.other:
            row.update({"Other weight: share (%)": pc(r.B_other), "Other weight: rank": rank(r.rank_other)})
        rows.append(row)
    f = pd.DataFrame(rows)
    b = r"$B$ (\%)"
    cols = [("", "Rank"), ("", "Residue")] + ([(b, "Mean"), (b, "Range of the runs"), (b, "Runs")] if many else [("$B$", r"(\%)")])
    cols += [(r"$b$ by target group (\%)", tex(x)) for x in G]
    cols += [("Hop graph", r"$B$ (\%)"), ("Hop graph", "Rank"), ("Shuffle test", "$z$ plain"), ("Shuffle test", "$z$ strat.")]
    cols += [("Shuffle test", r"$p \le 0.05$ plain"), ("Shuffle test", r"$p \le 0.05$ strat.")] if many else \
        [("Shuffle test", "$p$ plain"), ("Shuffle test", "$p$ strat.")]
    cols += [("Removal", rf"Mean $\Delta${tex(u)}"), ("Removal", r"Lost (\%)")]
    if S.other:
        name = tex(S.other.get("label", "Other weight"))
        cols += [(name, r"$b$ (\%)"), (name, "Rank")]
    return Table(f"app_routers_{slug(cond)}", "rl" + "r" * (len(cols) - 2), head_rows(cols), rows_of(f), f)


def windows_table(D):
    """Pairs with a path and path length in every window (app_windows)."""
    p = D["paths"]
    w = p[(p.level == "window") & (p.group == "all")]
    total, u = int(w.pairs.iloc[0]), unit(S.unit)
    cols = {"Condition": w.condition, "Run": w.run.map(S.label), "Window": w.window.astype(int)}
    if {"t_first_ns", "t_last_ns"} <= set(w.columns):
        cols["Time (ns)"] = [f"{a:.1f}–{b:.1f}" for a, b in zip(w.t_first_ns, w.t_last_ns)]
    if "frames" in w.columns:
        cols["Frames"] = w.frames.astype(int)
    cols.update({"Pairs with a path": [f"{int(x):,}" for x in w.pairs_with_path],
                 f"Of {total:,} (%)": w.share_with_path.map(pc), f"Median d{u}": w.d_median.map(lambda x: num(x, S.nd))})
    if S.kbt:
        cols[f"K at the median d{unit(S.kunit)}"] = w.K_d_median.map(stiff)
    cols["Steps, median"] = w.n_median.map(lambda x: num(x, 0))
    f = pd.DataFrame(cols).reset_index(drop=True)
    body, last = [], None
    for r in f.itertuples(index=False):                        # the run names its condition: no condition column
        if last is not None and r.Run != last:
            body.append(r"\addlinespace")
        cells = [tex(x) for x in r[1:]]
        if r.Run == last:
            cells[0] = ""
        body.append(" & ".join(cells) + r" \\")
        last = r.Run
    names = list(f.columns)[1:]
    head = {"Pairs with a path": ("Pairs with a path", "Number"), f"Of {total:,} (%)": ("Pairs with a path", rf"Of {tex(f'{total:,}')} (\%)"),
            f"Median d{u}": ("Median $d$", tex(S.unit)), f"K at the median d{unit(S.kunit)}": ("$K$ at the median", f"$d$ {tex(unit(S.kunit)).strip()}"),
            "Steps, median": ("Steps,", "median")}
    cols = [head.get(n, ("", tex(n))) for n in names]
    return Table("app_windows", "l" + "r" * (len(names) - 1), head_rows(cols), body, f)


def end_residues_table(D, least=0.10):
    """Sources and targets with B of at least 10 % in some condition (app_end_residues)."""
    e = D["end_residues"]
    e = e[e.level == "condition"]
    keep = e.groupby("node").B.max()                           # NaN: an end of every pair, without a router share
    e = e[e.node.map(keep) >= least]
    rows = []
    for node, g in e.groupby("node", sort=True):
        g = g.set_index("condition")
        first = g.iloc[0]
        row = {"Residue": first.residue, "Role": "source" if first.role == "source" else "target"}
        for c in S.conds:
            row[f"{c} (%)"] = pc(g.B[c])
            if c in S.multi:
                row[f"{c}: range of the runs (%)"] = span(g.B_run_min[c], g.B_run_max[c])
        rows.append(row)
    f = pd.DataFrame(rows, columns=["Residue", "Role"] + [x for c in S.conds for x in
                                    ([f"{c} (%)"] + ([f"{c}: range of the runs (%)"] if c in S.multi else []))])
    cols = [("", "Residue"), ("", "Role")]
    for c in S.conds:
        cols += [(rf"{tex(c)} (\%)", "Mean"), (rf"{tex(c)} (\%)", "Range of the runs")] if c in S.multi else [("", rf"{tex(c)} (\%)")]
    return Table("app_end_residues", "ll" + "r" * (len(cols) - 2), head_rows(cols), rows_of(f), f)


# ------------------------------------------------------------------------------------- contacts and weights: tables
def hop_table(D):
    """Router sets, rank correlation and concentration with the weighted and the hop length (contacts_hop)."""
    h, w = D["hop_comparison"], S.weight
    i0, f1, f2 = (lambda x: f"{x:.0f}"), (lambda x: num(x, 1)), (lambda x: num(x, 2))
    columns = {"Routers in common": "routers_common", "ρ": "rho_weighted_hop", f"T1, {w} (%)": "T1",
               "T1, hop (%)": "T1_hop", f"T20, {w}": "T20", "T20, hop": "T20_hop", f"N_eff, {w}": "N_eff",
               "N_eff, hop": "N_eff_hop"}
    fmt = {"Routers in common": i0, "ρ": f2, f"T1, {w} (%)": pc, "T1, hop (%)": pc, f"T20, {w}": f1,
           "T20, hop": f1, f"N_eff, {w}": i0, "N_eff, hop": i0}
    f = with_run_range(h, columns, fmt)
    W = tex(cap(w))
    cols = [("", "Condition"), ("Routers in", "common"), ("", r"$\rho$"), (r"$T_1$ (\%)", W), (r"$T_1$ (\%)", "Hop"),
            ("$T_{20}$", W), ("$T_{20}$", "Hop"), (r"$N_{\mathrm{eff}}$", W), (r"$N_{\mathrm{eff}}$", "Hop")]
    return Table("contacts_hop", "lrrrrrrrr", head_rows(cols), rows_of(f, indent=range_rows()), f)


def shuffle_routers_table(D):
    """Residues of the router set of each run whose B exceeds that of 95 % of the shuffles (contacts_shuffle_routers)."""
    r = D["routers_runs"]
    rows = []
    for run in S.runs:
        t = r[(r.run == run) & r.in_router_set]
        rows.append({"Condition": S.cond_of[run], "Run": S.label[run], "Router set": len(t),
                     "p ≤ 0.05, plain": int((t.plain_p_high <= P_LEVEL).sum()),
                     "p ≤ 0.05, stratified": int((t.strat_p_high <= P_LEVEL).sum()),
                     "Median z, plain": num(np.nanmedian(t.plain_z), 1),
                     "Median z, stratified": num(np.nanmedian(t.strat_z), 1),
                     "B below the shuffles (p ≤ 0.05), plain": int((t.plain_p_low <= P_LEVEL).sum()),
                     "B below the shuffles (p ≤ 0.05), stratified": int((t.strat_p_low <= P_LEVEL).sum())})
    f = pd.DataFrame(rows)
    cols = [("", "Condition"), ("", "Run"), ("Residues in the", "router set"), ("$B$ above the shuffles", "Plain"),
            ("$B$ above the shuffles", "Stratified"), ("Median $z$", "Plain"), ("Median $z$", "Stratified"),
            ("$B$ below the shuffles", "Plain"), ("$B$ below the shuffles", "Stratified")]
    return Table("contacts_shuffle_routers", "llrrrrrrr", head_rows(cols), blank_repeats(f), f)


def shuffle_common_table(D):
    """The residues that are in the router set of every condition, against the shuffles (contacts_shuffle_common).
    A condition with several runs: mean z and the number of runs with p_high of 0.05 or less; a condition with one
    run: z and p_high of the run."""
    top, rc, rr = D["routers_top"], D["routers_conditions"], D["routers_runs"]
    every = top[top.conditions_in_router_set == len(S.conds)].sort_values("node")
    rows, body = [], []
    for kind, label in (("plain", "Plain shuffle"), ("strat", "Stratified shuffle")):
        body.append((r"\addlinespace" + "\n" if body else "") + rf"\multicolumn{{{1 + len(S.conds)}}}{{l}}{{\emph{{{label}}}}} \\")
        for r in every.itertuples():
            row = {"Shuffle": label, "Residue": r.residue}
            for cond in S.conds:
                if cond in S.multi:
                    c = rc[(rc.node == r.node) & (rc.condition == cond)].iloc[0]
                    row[cond] = f"{num(c[f'{kind}_z_mean'], 1)} ({int(c[f'{kind}_runs_p_high_0.05'])} of {len(S.cond_runs[cond])})"
                else:
                    x = rr[(rr.node == r.node) & (rr.condition == cond)].iloc[0]
                    row[cond] = f"{num(x[f'{kind}_z'], 1)} ({x[f'{kind}_p_high']:.3f})"
            rows.append(row)
            body.append(r"\quad " + " & ".join(tex(row[k]) for k in ["Residue"] + S.conds) + r" \\")
    f = pd.DataFrame(rows, columns=["Shuffle", "Residue"] + S.conds)
    head = ["Residue & " + " & ".join(tex(c) for c in S.conds) + r" \\"]
    return Table("contacts_shuffle_common", "l" + "r" * len(S.conds), head, body, f)


def shuffle_pairs_table(D):
    """Observed path lengths against those of the shuffled graphs, per condition (contacts_shuffle_pairs)."""
    sp = D["shuffle_pairs"]
    sp = sp[sp.group == "all"]
    f2 = lambda x: num(x, 2)                                                                         # noqa: E731
    parts = {}
    for kind, label in (("plain", "plain"), ("strat", "stratified")):
        t = sp[sp.shuffle == kind]
        columns = {f"Longer (%), {label}": "share_p_longer_0.05", f"Shorter (%), {label}": "share_p_shorter_0.05",
                   f"d / shuffled d, {label}": "ratio_median"}
        fmt = {f"Longer (%), {label}": pc, f"Shorter (%), {label}": pc, f"d / shuffled d, {label}": f2}
        parts[kind] = with_run_range(t, columns, fmt)
    f = pd.concat([parts["plain"], parts["strat"].drop(columns="Condition")], axis=1)   # same rows in both
    cols = [("", "Condition")] + [(g, x) for g in ("Plain shuffle", "Stratified shuffle")
                                  for x in (r"Longer (\%)", r"Shorter (\%)", "$d$ / shuffled $d$")]
    return Table("contacts_shuffle_pairs", "lrrrrrr", head_rows(cols), rows_of(f, indent=range_rows()), f)


def knockout_rows(t):
    u = unit(S.unit)
    return pd.DataFrame({"Run": t.run.map(S.label), "Residue": t.residue,
                         "Paths through it (%)": (t.lengthened + t.lost).map(pc), "Lost (%)": t.lost.map(lambda x: pc(x, 2)),
                         f"Mean Δ{u}": t.mean_delta.map(lambda x: num(x, S.nd)),
                         f"Largest Δ{u}": t.max_delta.map(lambda x: num(x, 2))}).reset_index(drop=True)


def knockout_head():
    u = tex(unit(S.unit))
    return [rf"Run & Residue & Paths through it (\%) & Lost (\%) & Mean $\Delta${u} & Largest $\Delta${u} \\"]


def knockout_table(D):
    """Removal of the first-ranked residue or residues of each run (contacts_knockout)."""
    r, k = D["routers_runs"], D["knockout"]
    first = r[r["rank"] == 1][["run", "node"]]
    k = k[(k.level == "run") & (k.group == "all")].merge(first, on=["run", "node"])
    f = knockout_rows(run_order(k.sort_values("node")))
    return Table("contacts_knockout", "llrrrr", knockout_head(), blank_repeats(f), f)


def knockout_extremes_table(D, n=6):
    """The removals with the largest share of lost pairs, and those with the largest mean added length."""
    k = D["knockout"]
    k = k[(k.level == "run") & (k.group == "all") & (k.runs_listed > 0)]
    lost = k[k.lost > 0].sort_values(["lost", "run", "node"], ascending=[False, True, True]).head(n)
    added = k.sort_values(["mean_delta", "run", "node"], ascending=[False, True, True]).head(n)
    a, b = knockout_rows(lost), knockout_rows(added)
    f = pd.concat([a.assign(Block="pairs that lose every path"), b.assign(Block="largest mean added length")],
                  ignore_index=True)
    body = []
    if len(a):
        body += [r"\multicolumn{6}{l}{\emph{Largest share of pairs that lose every path}} \\"]
        body += [r"\quad " + x for x in rows_of(a)] + [r"\addlinespace"]
    body += [r"\multicolumn{6}{l}{\emph{Largest mean added length}} \\"] + [r"\quad " + x for x in rows_of(b)]
    return Table("contacts_knockout_extremes", "llrrrr", knockout_head(), body, f)


def other_table(D):
    """Router sets with the weighted length (S), with the other weight (O) and in the hop graph (H) (contacts_other)."""
    g = D["other_comparison"]
    i0, f2 = (lambda x: f"{x:.0f}"), (lambda x: num(x, 2))
    columns = {"S ∩ O": "common_weighted_other", "S ∩ H": "common_weighted_hop", "O ∩ H": "common_other_hop",
               "S ∩ O ∩ H": "common_all_three", "ρ, S and O": "rho_weighted_other", "ρ, O and H": "rho_other_hop"}
    fmt = {"S ∩ O": i0, "S ∩ H": i0, "O ∩ H": i0, "S ∩ O ∩ H": i0, "ρ, S and O": f2, "ρ, O and H": f2}
    f = with_run_range(g, columns, fmt)
    cols = [("", "Condition")] + [("Routers in common", x) for x in (r"$S \cap O$", r"$S \cap H$", r"$O \cap H$", r"$S \cap O \cap H$")] + \
           [(r"Rank correlation $\rho$", "$S$ and $O$"), (r"Rank correlation $\rho$", "$O$ and $H$")]
    return Table("contacts_other", "lrrrrrr", head_rows(cols), rows_of(f, indent=range_rows()), f)


def all_tables(D):
    """Every table the study has something for, in the order of the report."""
    t = [length_table(D)]
    if len(S.groups) > 1:
        t.append(groups_table(D))
    t += [steps_table(D), weakest_table(D)]
    if "entry_exit" in D:
        t.append(entry_table(D))
        if len(S.groups) > 1:
            t.append(entry_own_table(D))
        t.append(crossings_table(D))
    if "condition_changes" in D:
        t.append(changes_table(D))
    t += [hop_table(D), shuffle_routers_table(D), shuffle_common_table(D), shuffle_pairs_table(D), knockout_table(D),
          knockout_extremes_table(D)]
    if "other_comparison" in D:
        t.append(other_table(D))
    t += [x for x in [regions_table()] if x is not None]
    t += [rank_table(D, c) for c in S.conds] + [windows_table(D), end_residues_table(D)]
    return t


# ------------------------------------------------------------------------------------- figure: routers and regions
def ordered(values, order):
    """values sorted by their place in order; values that are not in it keep their own order behind the others."""
    order = list(order or [])
    return sorted(values, key=lambda x: (order.index(x) if x in order else len(order)))


def draw_matrix(ax, V, x0, bold=None):
    """Shares V (rows x conditions, fractions) as a heat matrix with the value (%) in every cell; bold cells in bold
    ink, the others muted. Data units: one column per condition, one row per entry; labels go at x < 0."""
    n, nc = V.shape
    ax.imshow(100 * V, cmap=CMAP, vmin=0, vmax=100, extent=(0, nc, n, 0), aspect="auto", interpolation="nearest", zorder=1)
    for y in range(n + 1):
        ax.plot([0, nc], [y, y], color="white", lw=0.5, zorder=2)
    for x in range(nc + 1):
        ax.plot([x, x], [0, n], color="white", lw=0.5, zorder=2)
    for i in range(n):
        for j in range(nc):
            v = 100 * V[i, j]
            b = bold is None or bold[i, j]
            ax.text(j + 0.5, i + 0.55, f"{v:.0f}", ha="center", va="center", fontsize=FS - 1.8, zorder=3,
                    color="white" if v >= 45 else (INK if b else INK3),
                    fontweight="bold" if bold is not None and b else "normal")
    for j, h in enumerate(S.conds):
        ax.text(j + 0.35, -0.35, h, ha="left", va="bottom", rotation=45, fontsize=FS - 1.5, color=INK2)
    ax.set_xlim(x0, nc + 0.02)
    ax.set_ylim(n + 0.05, -0.05)
    ax.axis("off")


def router_matrix(D):
    """Rows of panel a: every residue in the router set of at least one condition, chain by chain in sequence order."""
    t = D["routers_top"].copy()
    chains = ordered(dict.fromkeys(t.sort_values("node").chain), S.cfg_order("chain_order"))
    t = t.sort_values(["chain", "node"], key=lambda s: s.map(chains.index) if s.name == "chain" else s)
    V = t[[f"B_{slug(c)}" for c in S.conds]].to_numpy(dtype=float)
    R = t[[f"rank_{slug(c)}" for c in S.conds]].to_numpy(dtype=float)
    return t.reset_index(drop=True), np.nan_to_num(V), R <= S.top


def region_matrix(D):
    """Rows of panel b: the domains, and every named region with at least REGION_MIN of the paths somewhere."""
    r = D["regions"]
    r = r[(r.level == "condition") & (r.group == "all")]
    info = r.drop_duplicates("region").set_index("region")[["kind", "domain", "element", "n_residues"]]
    W = r.pivot(index="region", columns="condition", values="share")[S.conds]
    rows = []
    for d in ordered(S.domains, S.cfg_order("domain_order")):   # every domain, followed by its named regions
        named = info[(info.kind == "named region") & (info.domain == d)]
        rows += [d] + [x for x in named.index if W.loc[x].max() >= REGION_MIN]
    return info.loc[rows].reset_index(), np.nan_to_num(W.loc[rows].to_numpy(dtype=float))


def residue_panel(ax, t, V, bold, x0, inch):
    """Contiguous residues of the same domain and region share one label; bold: in that condition's router set."""
    draw_matrix(ax, V, x0, bold)
    nc = V.shape[1]
    key = [(c, d, short_region(e)) for c, d, e in zip(t.chain, t.domain, t.region)]
    start = 0
    for i in range(1, len(t) + 1):
        if i == len(t) or key[i] != key[start]:
            _, dom, el = key[start]
            ax.text(-0.49 * inch, (start + i) / 2, f"{dom} {el}" if el else dom, ha="right", va="center",
                    fontsize=FS - 1.5, color=INK2)
            if i - start > 1:
                ax.plot([-0.43 * inch] * 2, [start + 0.2, i - 0.2], color=INK3, lw=0.5)
            start = i
    for i, r in enumerate(t.itertuples()):
        name = f"{str(r.resname).title()}{r.resid}" if isinstance(r.resname, str) and r.resname else str(r.resid)
        ax.text(-0.043 * inch, i + 0.55, name, ha="right", va="center", fontsize=FS - 1.5, color=INK)
    for c in dict.fromkeys(t.chain):
        rows = [i for i, x in enumerate(t.chain) if x == c]
        a, b = rows[0], rows[-1] + 1
        ax.plot([x0, nc], [a, a], color=INK3, lw=0.6, zorder=4)
        if t.domain[rows].nunique() > 1:                       # a chain of one domain is named by its domain labels
            ax.text(x0 + 0.03 * inch, (a + b) / 2, c, rotation=90, ha="left", va="center", fontsize=FS - 1.3,
                    color=INK, fontweight="bold")
    ax.plot([x0, nc], [len(t), len(t)], color=INK3, lw=0.6, zorder=4)


def region_panel(ax, order, W, x0, inch):
    draw_matrix(ax, W, x0)
    nc = W.shape[1]
    for i, r in enumerate(order.itertuples()):
        if r.kind == "domain":
            ax.plot([x0, nc], [i, i], color=INK3, lw=0.6, zorder=4)
            ax.text(x0 + 0.03 * inch, i + 0.55, r.domain, ha="left", va="center", fontsize=FS - 1.3, color=INK,
                    fontweight="bold")
        else:
            ax.text(x0 + 0.2 * inch, i + 0.55, short_region(r.element), ha="left", va="center", fontsize=FS - 1.5, color=INK2)
    ax.plot([x0, nc], [len(order), len(order)], color=INK3, lw=0.6, zorder=4)


def router_region_figure(D):
    """(a) residues x conditions, (b) domains and regions x conditions; one colour scale (0-100 %) for both."""
    t, V, bold = router_matrix(D)
    order, W = region_matrix(D)
    n_res, n_reg, nc = len(t), len(order), len(S.conds)
    width, label_in, gap_in = 6.5, 1.22, 0.23
    col_in = min(0.36, (width - 0.07 - 2 * label_in - gap_in) / (2 * nc))   # inches per condition column
    inch = 1 / col_in                                                       # data units per inch
    x0 = -label_in * inch
    head, foot = 0.62, 0.75
    H = max(n_res, n_reg) * ROW_IN + head + foot
    with matplotlib.rc_context(RC):
        fig = plt.figure(figsize=(width, H))
        w = (nc + 0.02 - x0) * col_in
        ax = fig.add_axes([0.01, 1 - (head + n_res * ROW_IN) / H, w / width, n_res * ROW_IN / H])
        residue_panel(ax, t, V, bold, x0, inch)
        ax.text(x0, -3.2, "(a) residues in a router set", ha="left", va="bottom", fontsize=FS, color=INK)
        ax2 = fig.add_axes([0.01 + (w + gap_in) / width, 1 - (head + n_reg * ROW_IN) / H, w / width, n_reg * ROW_IN / H])
        region_panel(ax2, order, W, x0, inch)
        named = (order.kind == "named region").any()
        ax2.text(x0, -3.2, "(b) domains and named regions" if named else "(b) domains", ha="left", va="bottom",
                 fontsize=FS, color=INK)
        cax = fig.add_axes([0.35, 0.42 / H, 0.3, 0.1 / H])
        cb = fig.colorbar(plt.cm.ScalarMappable(cmap=CMAP, norm=plt.Normalize(0, 100)), cax=cax, orientation="horizontal")
        cb.set_label("share of the optimal paths (%)", fontsize=FS - 1, color=INK2)
        cb.ax.tick_params(labelsize=FS - 1.5, length=2, colors=INK2)
        cb.outline.set_visible(False)
    return fig


# ------------------------------------------------------------------------------------- figure: maps
def projection():
    """Screen coordinates of the residue positions, one view for every map. v points from the centroid of the
    targets to the centroid of the sources. u points from the chains named left to those named right in "view", or,
    without a view, along the widest direction of the structure; it is made perpendicular to v. The origin is the
    mean position of all residues."""
    xyz = pd.read_csv(S.positions).set_index("node").sort_index()
    nodes = node_table()
    ends = pd.read_csv(S.inputs / "endpoints.csv", keep_default_na=False, dtype=str)
    X = xyz.loc[np.arange(len(nodes)), ["x", "y", "z"]].to_numpy(dtype=float)
    src, tgt = (ends.node[ends.role == r].astype(int).to_numpy() for r in ("source", "target"))
    chain = chain_of(nodes).to_numpy()
    up = X[src].mean(axis=0) - X[tgt].mean(axis=0)
    up /= np.linalg.norm(up)
    Y = X - X.mean(axis=0)
    if S.view:
        right = X[np.isin(chain, S.view["right"])].mean(axis=0) - X[np.isin(chain, S.view["left"])].mean(axis=0)
    else:
        flat = Y - np.outer(Y @ up, up)
        right = np.linalg.svd(flat, full_matrices=False)[2][0]
        if (flat[chain == chain[0]] @ right).mean() > 0:       # the first chain of nodes.csv lies on the left
            right = -right
    right = right - right.dot(up) * up
    right /= np.linalg.norm(right)
    return pd.DataFrame({"u": Y @ right, "v": Y @ up, "chain": chain}, index=np.arange(len(nodes)))


def position_facts():
    """Distances in the table of positions, and whether the residues of a chain are joined in the maps.
    contact: between the two residues of every contact of the first run; follow: between residues that follow each
    other in a chain of nodes.csv. In a structure the second are as close as the first; in a schematic layout they
    are not, and a trace would cross the picture. "map_traces" of the study file overrides the decision."""
    if not hasattr(S, "_layout"):
        xyz = pd.read_csv(S.positions).set_index("node").sort_index()
        nodes = node_table()
        X = xyz.loc[np.arange(len(nodes)), ["x", "y", "z"]].to_numpy(dtype=float)
        chain = chain_of(nodes).to_numpy()
        e = pd.read_parquet(S.inputs / S.runs[0] / "edges.parquet", columns=["node_i", "node_j"]).drop_duplicates()
        contact = np.linalg.norm(X[e.node_i.to_numpy()] - X[e.node_j.to_numpy()], axis=1)
        nxt = np.flatnonzero(chain[1:] == chain[:-1])
        follow = np.linalg.norm(X[nxt + 1] - X[nxt], axis=1)
        like = bool(len(follow) and len(contact) and np.percentile(follow, 90) <= np.percentile(contact, 90))
        S._layout = (contact, follow, bool(S.rep["map_traces"]) if "map_traces" in S.rep else like)
    return S._layout


def chain_colour(P):
    chains = list(dict.fromkeys(P.chain))
    return {c: S.chain_colors.get(c, PALETTE[i % len(PALETTE)]) for i, c in enumerate(chains)}


def draw_trace(ax, P, alpha=0.35):
    """The residues of every chain joined in the order of nodes.csv, or as dots: see position_facts()."""
    traces = position_facts()[2]
    for c, colour in chain_colour(P).items():
        s = P[P.chain == c].sort_index()
        if traces:
            ax.plot(s.u, s.v, color=colour, lw=1.0, alpha=alpha, zorder=1, solid_capstyle="round")
        else:
            ax.plot(s.u, s.v, ls="", marker="o", ms=2.2, mfc=colour, mec="none", alpha=min(1.0, alpha + 0.3), zorder=1)
    ax.set_aspect("equal")
    ax.axis("off")


def width(share):
    return LW_PER_PCT * 100 * share


def map_data(D, cond):
    """Edges and leading routers of one condition: (edges with f >= MAP_MIN, routers of rank 3 or better)."""
    e = D["edges"]
    e = e[(e.level == "condition") & (e.group == "all") & (e.condition == cond) & (e.f >= MAP_MIN)]
    r = D["routers_conditions"]
    r = r[(r.condition == cond) & (r["rank"] <= 3)].sort_values(["rank", "node"])
    return e.sort_values("f"), r


def set_frame(ax, P, title, grow=0.0):
    """Limits of a map panel and its title, which starts above the left end of the structure. grow: extra free
    space on every side, as a part of the size of the structure."""
    ur, vr = P.u.max() - P.u.min(), P.v.max() - P.v.min()
    ax.set_xlim(P.u.min() - MAP_PAD - grow * ur, P.u.max() + MAP_PAD + grow * ur)
    ax.set_ylim(P.v.min() - 0.10 * vr - grow * vr, P.v.max() + 0.09 * vr + grow * vr)
    ax.set_title(title, fontsize=FS, loc="left", color=INK, pad=1, x=MAP_PAD / (ur + 2 * MAP_PAD))


def draw_map(ax, P, edges, routers, title):
    """Edges with a share of at least MAP_MIN (line width proportional to the share); the routers of rank 3 or better
    circled and listed."""
    draw_trace(ax, P)
    vr = P.v.max() - P.v.min()
    for a, b, s in zip(edges.node_i, edges.node_j, edges.f):
        pa, pb = P.loc[int(a)], P.loc[int(b)]
        ax.plot([pa.u, pb.u], [pa.v, pb.v], color=INK, lw=width(s), alpha=0.85, solid_capstyle="round", zorder=3)
    for v in routers.node:
        ax.plot(P.loc[int(v), "u"], P.loc[int(v), "v"], "o", ms=3.6, mfc="white", mec=INK, mew=0.8, zorder=5)
    set_frame(ax, P, f"{title} ({len(edges)} edges)")
    ax.text(0.99, 0.01, "\n".join(f"{n} {100 * s:.0f} %" for n, s in zip(routers.residue, routers.B)),
            transform=ax.transAxes, ha="right", va="bottom", fontsize=FS - 1.4, color=INK, linespacing=1.15)
    ax.text(P.u.min(), P.v.max() + 0.027 * vr, S.sources, fontsize=FS - 1.5, color=INK2, va="bottom")
    ax.text(P.u.min(), P.v.min() - 0.027 * vr, S.targets, fontsize=FS - 1.5, color=INK2, va="top")


def legend_handles():
    lines = [Line2D([], [], color=INK, lw=width(s), label=f"{int(round(100 * s))} % of the paths") for s in (0.01, 0.1, 0.5)]
    router = [Line2D([], [], ls="", marker="o", ms=3.6, mfc="white", mec=INK, mew=0.8, label="router of rank 3 or better")]
    return lines + router


def key_anchor(P, chain):
    """The residue of the chain that lies farthest, in the view of the maps, from every residue of the other chains."""
    xy = P[["u", "v"]].to_numpy()
    own = (P.chain == chain).to_numpy()
    if own.all():
        return xy[int(np.linalg.norm(xy, axis=1).argmax())]
    apart = np.linalg.norm(xy[own][:, None, :] - xy[~own][None, :, :], axis=2).min(axis=1)
    return xy[own][int(apart.argmax())]


def draw_key(ax, P, panel_in):
    """Last panel: every chain named beside a dot in its colour, at the residue of the chain that lies farthest from
    the other chains, with the name set outward from the middle of the structure (colours alone do not separate
    many chains). panel_in: width of the panel in inches, to keep the names inside it."""
    draw_trace(ax, P, alpha=0.6)
    set_frame(ax, P, f"the {P.chain.nunique()} chains", grow=0.16)
    x0, x1 = ax.get_xlim()
    char = 0.6 * (FS - 1) / (panel_in * 72 / (x1 - x0))        # width of a character in the units of the positions
    centre = P[["u", "v"]].to_numpy().mean(axis=0)
    size = max(P.u.max() - P.u.min(), P.v.max() - P.v.min())
    halo = [pe.withStroke(linewidth=1.8, foreground="white")]
    for c, colour in chain_colour(P).items():
        a = key_anchor(P, c)
        out = a - centre
        out = out / (np.linalg.norm(out) or 1.0)
        t = a + 0.07 * size * out
        right = out[0] >= 0
        tx = min(t[0], x1 - char * (len(str(c)) + 1)) if right else max(t[0], x0 + char * (len(str(c)) + 1))
        ax.plot([a[0], tx], [a[1], t[1]], color=INK2, lw=0.5, zorder=3)
        ax.plot(a[0], a[1], "o", ms=2.6, mfc=colour, mec=INK, mew=0.5, zorder=5)
        ax.text(tx, t[1], c, fontsize=FS - 1, color=INK, zorder=6, path_effects=halo, va="center",
                ha="left" if right else "right")


TITLE_IN, LEGEND_IN = 0.2, 0.3       # inches above each row of panels and below the last row


def condition_maps(D):
    """One panel per condition, and the chains named in the panel after the last condition."""
    P = projection()
    vr = P.v.max() - P.v.min()
    ur, vh = P.u.max() - P.u.min() + 2 * MAP_PAD, 1.19 * vr
    n = len(S.conds) + 1
    width_in, ncols = 6.5, (n if n <= 4 else 3)                # four panels in one row: no row for the key alone
    nrows = -(-n // ncols)
    pw = width_in / ncols
    ph = pw * vh / ur
    h = nrows * (ph + TITLE_IN) + LEGEND_IN
    with matplotlib.rc_context(RC):
        fig, axes = plt.subplots(nrows, ncols, figsize=(width_in, h), squeeze=False)
        fig.subplots_adjust(left=0, right=1, top=1 - TITLE_IN / h, bottom=LEGEND_IN / h, wspace=0, hspace=TITLE_IN / ph)
        for ax, c in zip(axes.flat, S.conds):
            edges, routers = map_data(D, c)
            many = f"{len(S.cond_runs[c])} runs" if ncols == 4 else f"mean of {len(S.cond_runs[c])} runs"
            draw_map(ax, P, edges, routers, f"{c}, {many}" if c in S.multi else c)
        draw_key(axes.flat[len(S.conds)], P, pw)
        for ax in axes.flat[n:]:
            ax.axis("off")
        fig.legend(handles=legend_handles(), loc="lower center", ncol=4, frameon=False, fontsize=FS - 1,
                   handlelength=1.8, columnspacing=1.4, labelcolor=INK2)
    return fig


# ------------------------------------------------------------------------------------- figure: weighted against hop
LIM = 100                           # axis limit (%), the same in every panel
NAMED = 3                           # routers named in a panel on each side: the largest differences B - B_hop
SIDE_IN = 1.76                      # side of a square panel in inches
UNIT_PT = SIDE_IN * 72 / LIM        # points per percentage point on the axes
NAME_PT = FS - 2                    # font size of the names
# places tried for a name around its point: (direction x, direction y, horizontal and vertical alignment)
AROUND = ((1, 0, "left", "center"), (-1, 0, "right", "center"), (0, 1, "center", "bottom"), (0, -1, "center", "top"),
          (0.7, 0.7, "left", "bottom"), (-0.7, 0.7, "right", "bottom"), (0.7, -0.7, "left", "top"),
          (-0.7, -0.7, "right", "top"))
RADII = (3.0, 6.0, 9.5, 13.5, 18.0, 23.0, 29.0)    # distances of a name from its point that are tried (% points)
MARK = 1.6                                         # half the side of the square kept free around a marked point
SAME = 1.0                                         # points that lie closer than this share one name block
CONFLICT = 100                                     # summed cost from which a layout counts as not clean


def kinds():
    """Kinds of points of the scatter figure: (label, colour, marker, size)."""
    return {"both": ("router with both lengths", "#256abf", "o", 13),
            "weighted": (f"router with the {S.weight} length only", "#eb6834", "^", 15),
            "hop": ("router with the hop length only", "#1baf7a", "v", 15),
            "other": ("other residue", "#c9c8c4", "o", 4)}


def scatter_points(D, cond):
    """Points of one panel: every residue that is not an end residue and lies on a path with one of the two lengths."""
    r = D["routers_conditions"]
    t = r[(r.condition == cond) & ((r.B > 0) | (r.B_hop > 0))].copy()
    t["kind"] = np.select([t.in_router_set & t.in_router_set_hop, t.in_router_set, t.in_router_set_hop],
                          ["both", "weighted", "hop"], default="other")
    t["name"] = [f"{d} {str(rn).title()}{ri}" if isinstance(rn, str) and rn else f"{d} {ri}"
                 for d, rn, ri in zip(t.domain, t.resname, t.resid)]
    return t


def gap(box, px, py):
    """Distance of the points (px, py) from the rectangle box = (x0, x1, y0, y1); 0 inside it."""
    return np.hypot(np.maximum(np.maximum(box[0] - px, px - box[1]), 0), np.maximum(np.maximum(box[2] - py, py - box[3]), 0))


def crossing(a, b):
    """True if the line segments a and b, each (x1, y1, x2, y2), cross."""
    def side(p, q, r):
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    p, q, r, s = a[:2], a[2:], b[:2], b[2:]
    return side(p, q, r) * side(p, q, s) < 0 and side(r, s, p) * side(r, s, q) < 0


def touching(box, line):
    """True if the line segment (x1, y1, x2, y2) passes through the rectangle box or within 0.6 of it."""
    return bool((gap(box, np.linspace(line[0], line[2], 13), np.linspace(line[1], line[3], 13)) < 0.6).any())


def layout(pts, px, py):
    """Places of the names of pts = [(text, x, y), ...], set one after the other in this order.

    Every name is tried around its point (right, left, above, below and on the diagonals) at growing distances,
    inside the panel, and takes the place with the smallest cost. In falling order of cost: it covers a name placed
    before; its line crosses a line drawn before, or a name and a line touch; it covers a marked point; a marked
    point lies as near to the name as its own point (the name could be read as belonging to it); its distance. A
    name that is not right beside its point, or that has another point as near, is joined to its point by a line.
    A text can have several rows (points that coincide share one name block).
    Returns (summed cost, [(text, x, y, horizontal alignment, vertical alignment, line or None), ...])."""
    cw, ch = 0.56 * NAME_PT / UNIT_PT, 1.2 * NAME_PT / UNIT_PT        # width of a character and height of a line
    names, lines, places, total = [], [], [], 0.0
    for text, x, y in pts:
        rows = text.split("\n")
        w, h, best = cw * max(len(r) for r in rows), ch * len(rows), None
        others = np.hypot(px - x, py - y) > SAME
        for r in RADII:
            for dx, dy, ha, va in AROUND:
                tx, ty = x + r * dx, y + r * dy
                x0 = tx if ha == "left" else (tx - w if ha == "right" else tx - w / 2)
                y0 = ty if va == "bottom" else (ty - h if va == "top" else ty - h / 2)
                box = (x0, x0 + w, y0, y0 + h)
                if box[0] < 1 or box[1] > LIM - 1 or box[2] < 1 or box[3] > LIM - 1:
                    continue
                d = gap(box, px[others], py[others])
                near = int((d < float(gap(box, x, y)) + 1.0).sum())
                line = (x, y, min(max(x, box[0]), box[1]), min(max(y, box[2]), box[3])) if r > RADII[0] or near else None
                over = sum(1 for b in names if box[0] < b[1] and b[0] < box[1] and box[2] < b[3] and b[2] < box[3])
                cross = sum(1 for b in lines if touching(box, b))
                if line is not None:
                    cross += sum(1 for b in lines if crossing(line, b)) + sum(1 for b in names if touching(b, line))
                cost = (1000 * over + 300 * cross + 100 * int((d < MARK).sum())
                        + (10 * near if r < RADII[1] else 2 * min(near, 3)) + 0.5 * r)
                if best is None or cost < best[0]:
                    best = (cost, tx, ty, ha, va, box, line)
        if best is None:                                      # no free place inside the panel: leave the name out
            continue
        cost, tx, ty, ha, va, box, line = best
        total += cost
        names.append(box)
        if line is not None:
            lines.append(line)
        places.append((text, tx, ty, ha, va, line))
    return total, places


def place_labels(ax, groups, points):
    """Names of points. groups: lists of (text, x, y), one list per part of the panel; points: (x, y) of every
    marked point. The names are set by layout() with the groups one after the other, in every order inside each
    group, and the order with the smallest summed cost is drawn. If a name then still covers a marked point or
    touches a line (cost of CONFLICT or more), every order of all names is tried."""
    if not points or not any(groups):
        return
    px, py = (np.array(v, dtype=float) for v in zip(*points))
    orders = itertools.product(*(itertools.permutations(g) for g in groups))
    cost, places = min((layout([p for g in order for p in g], px, py) for order in orders), key=lambda r: r[0])
    if cost >= CONFLICT:
        orders = itertools.permutations([p for g in groups for p in g])
        cost, places = min((layout(list(order), px, py) for order in orders), key=lambda r: r[0])
    halo = [pe.withStroke(linewidth=1.8, foreground="white")]
    for text, tx, ty, ha, va, line in places:
        ax.text(tx, ty, text, ha=ha, va=va, fontsize=NAME_PT, color=INK, zorder=5, path_effects=halo, linespacing=1.0)
        if line is not None:
            ax.plot(line[::2], line[1::2], color=INK2, lw=0.4, zorder=4)


def named_routers(t):
    """Index of the routers named in a panel: among the residues of either router set, the NAMED with the largest
    B - B_hop (more paths with the weighted length) and the NAMED with the smallest (more paths in the hop graph).
    Equal differences are taken in the order of the residues. A residue is named once."""
    s = t[t.kind != "other"].sort_values("node")
    d = (s.B - s.B_hop).round(12).sort_values(kind="stable")
    upper = list(d.index[::-1][:NAMED])
    return upper, [k for k in d.index[:NAMED] if k not in upper]


def name_blocks(pts):
    """pts = [(name, x, y), ...] with the names of points that coincide (closer than SAME) joined into one block
    of several rows, set at the first of these points."""
    blocks = []
    for name, x, y in pts:
        for b in blocks:
            if np.hypot(b[1] - x, b[2] - y) < SAME:
                b[0] += "\n" + name
                break
        else:
            blocks.append([name, x, y])
    return [tuple(b) for b in blocks]


def scatter_panel(ax, t):
    x, y = 100 * t.B_hop.to_numpy(), 100 * t.B.to_numpy()
    ax.plot([0, LIM], [0, LIM], color=INK3, lw=0.6, zorder=1)
    if t.in_router_set.any():
        ax.axhline(100 * t.B[t.in_router_set].min(), color=INK3, lw=0.5, ls=(0, (2, 2)), zorder=1)
    if t.in_router_set_hop.any():
        ax.axvline(100 * t.B_hop[t.in_router_set_hop].min(), color=INK3, lw=0.5, ls=(0, (2, 2)), zorder=1)
    for kind in ("other", "hop", "weighted", "both"):
        _, colour, marker, size = kinds()[kind]
        sel = (t.kind == kind).to_numpy()
        ax.scatter(x[sel], y[sel], s=size, color=colour, marker=marker, lw=0, zorder=2 if kind == "other" else 3,
                   clip_on=False)                              # a point at 0 or 100 % is drawn whole
    routers = t[t.kind != "other"]
    upper, lower = named_routers(t)
    groups = [name_blocks([(t["name"][k], 100 * t.B_hop[k], 100 * t.B[k]) for k in part]) for part in (upper, lower)]
    place_labels(ax, groups, list(zip(100 * routers.B_hop, 100 * routers.B)))
    ax.set_xlim(0, LIM)
    ax.set_ylim(0, LIM)
    ticks = np.arange(0, LIM + 1, 20)
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.tick_params(labelsize=FS - 1.5, length=2, color=INK3, labelcolor=INK2)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK3)
        ax.spines[side].set_linewidth(0.6)
    return list(t["name"][upper + lower])


def scatter_figure(D):
    """Router share with the weighted length against that in the hop graph: one panel per condition, and the legend
    in the place after the last panel."""
    left, bottom, top_m, side, gx, gy, W = 0.48, 0.42, 0.22, SIDE_IN, 0.28, 0.42, 6.5
    n = len(S.conds) + 1
    nrows = -(-n // 3)
    H = bottom + nrows * side + (nrows - 1) * gy + top_m
    place = lambda k: divmod(k, 3)                                                                    # noqa: E731
    with matplotlib.rc_context(RC):
        fig = plt.figure(figsize=(W, H))
        for k, c in enumerate(S.conds):
            i, j = place(k)
            ax = fig.add_axes([(left + j * (side + gx)) / W, (bottom + (nrows - 1 - i) * (side + gy)) / H, side / W, side / H])
            t = scatter_points(D, c)
            scatter_panel(ax, t)
            ax.set_title(f"{c}: {int((t.kind == 'both').sum())} routers in common", fontsize=FS, color=INK, pad=3)
            if j == 0:
                ax.set_ylabel(f"router share, {S.weight} length (%)", fontsize=FS - 1, color=INK2)
            below = k + 3                                       # the panel under this one, if there is one
            if below >= len(S.conds):
                ax.set_xlabel("router share, hop length (%)", fontsize=FS - 1, color=INK2)
        handles = [Line2D([], [], marker=m, ls="", ms=np.sqrt(s) * 0.95, color=col, mew=0, label=lab)
                   for lab, col, m, s in kinds().values()]
        handles += [Line2D([], [], color=INK3, lw=0.6, label="equal shares"),
                    Line2D([], [], color=INK3, lw=0.5, ls=(0, (2, 2)), label="smallest share in a router set")]
        i, j = place(len(S.conds))
        fig.legend(handles=handles, loc="center", frameon=False, fontsize=FS - 1, handlelength=1.6, labelspacing=0.8,
                   labelcolor=INK2, bbox_to_anchor=((left + j * (side + gx) + side / 2) / W,
                                                    (bottom + (nrows - 1 - i) * (side + gy) + side / 2) / H))
    return fig


def figure_values(D):
    """The values drawn in the figures."""
    t, V, bold = router_matrix(D)
    a = t[["node", "node_id", "residue", "domain", "region"]].copy()
    for k, c in enumerate(S.conds):
        a[f"B {c}"], a[f"in the router set, {c}"] = V[:, k], bold[:, k]
    a.to_csv(S.numbers / "paths_routers_a.csv", index=False)
    order, W = region_matrix(D)
    b = order.copy()
    for k, c in enumerate(S.conds):
        b[f"share {c}"] = W[:, k]
    b.to_csv(S.numbers / "paths_routers_b.csv", index=False)
    rows = [map_data(D, c)[0][["condition", "node_i", "node_j", "residue_i", "residue_j", "class", "f"]] for c in S.conds]
    pd.concat(rows).to_csv(S.numbers / "paths_maps_edges.csv", index=False)
    rows = []
    for c in S.conds:
        t = scatter_points(D, c)
        upper, lower = named_routers(t)
        t["named"] = t.index.isin(upper + lower)
        rows.append(t[["condition", "node", "residue", "B", "B_hop", "rank", "rank_hop", "kind", "named"]])
    pd.concat(rows).to_csv(S.numbers / "contacts_scatter.csv", index=False)


# ------------------------------------------------------------------------------------- figure: maps of each run
def package_maps():
    """The optimal paths and the routers of each run, one panel per run, drawn by the package's own tool
    (plotting/path_maps.py): <figures>/app_paths_runs.pdf and app_routers_runs.pdf; the edge shares it counted go to
    <numbers>/maps/edge_usage.csv. Needs the positions and the repository of the package: the environment variable
    GCPATHS_CLONE, or the repository that holds this script. Returns False if one of them is missing."""
    clone = Path(os.environ.get("GCPATHS_CLONE", Path(__file__).resolve().parents[4]))
    tool = clone / "plotting" / "path_maps.py"
    if S.positions is None or not tool.is_file():
        return False
    work = S.numbers / "maps"
    work.mkdir(parents=True, exist_ok=True)
    own = lambda run, name: S.inputs / run / name if (S.inputs / run / name).is_file() else S.inputs / name  # noqa: E731
    rows = [{"title": S.label[run] if S.label[run] != run or S.cond_of[run] == run else f"{run} ({S.cond_of[run]})",
             "edges": S.inputs / run / "edges.parquet", "nodes": own(run, "nodes.csv"),
             "endpoints": own(run, "endpoints.csv"), "positions": S.positions,
             "routers": S.results / run / "routers" / "top_routers.csv"} for run in S.runs]
    pd.DataFrame(rows).to_csv(work / "runs.csv", index=False)
    env = dict(os.environ, PYTHONPATH=str(clone / "src"), PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", MPLBACKEND="Agg")
    env.setdefault("SOURCE_DATE_EPOCH", "0")                   # matplotlib then writes this as the creation date
    column = S.rep.get("map_color_column", "part")             # the residues are coloured by this column of nodes.csv
    nodes = pd.read_csv(rows[0]["nodes"], keep_default_na=False, dtype=str)
    labels = list(dict.fromkeys(nodes[column])) if column in nodes.columns else []
    colours = ",".join(f"{x}={S.chain_colors.get(x, PALETTE[i % len(PALETTE)])}" for i, x in enumerate(labels))
    coloured = bool(labels) and not any("," in x or "=" in x for x in labels)
    for command, made, name in (("paths", "path_usage.pdf", "app_paths_runs.pdf"), ("routers", "router_map.pdf", "app_routers_runs.pdf")):
        call = [sys.executable, str(tool), command, "--runs", str(work / "runs.csv"), "--ncols", str(min(4, len(rows))),
                "--out", str(work), "--format", "pdf", "--overwrite"]
        call += ["--color-column", column, "--colors", colours] if coloured else []
        # a scale bar only where a distance in the positions is a distance in the structure
        call += ["--scale-bar", str(S.rep.get("map_scale_bar", 50 if position_facts()[2] else 0)),
                 "--unit", str(S.rep.get("positions_unit", "Å"))]
        call += ["--right", S.rep["map_right"]] if S.rep.get("map_right") else []
        call += ["--label-top", "3"] if command == "routers" else []
        done = subprocess.run(call, capture_output=True, text=True, env=env)
        if done.returncode != 0:
            raise SystemExit(f"path_maps.py {command} failed:\n{done.stderr.strip() or done.stdout.strip()}")
        shutil.copyfile(work / made, S.figures / name)
        print("wrote", name)
    return True


# ------------------------------------------------------------------------------------- numbers for the text
def facts_paths(D):
    """Numbers of the section on the paths that are not cells of its tables."""
    sec, src = "paths", "summary: "
    p = D["paths"]
    w = p[(p.level == "window") & (p.group == "all")]
    total = int(w.pairs.iloc[0])
    number(sec, "runs", len(S.runs), "runs", "study.json")
    number(sec, "windows", len(w), "windows", src + "paths.csv")
    number(sec, "pairs per window", total, "pairs", src + "paths.csv")
    number(sec, "pairs with a path, all runs", int(w.pairs_with_path.sum()), "pairs", src + "paths.csv")
    number(sec, "pairs, all runs", int(w.pairs.sum()), "pairs", src + "paths.csv")
    number(sec, "share of pairs with a path, all runs", float(w.pairs_with_path.sum() / w.pairs.sum()), "share", src + "paths.csv")
    number(sec, f"windows with all {total:,} pairs", int((w.pairs_with_path == total).sum()), f"of {len(w)} windows", src + "paths.csv")
    number(sec, "fewest pairs with a path in a window", int(w.pairs_with_path.min()), "pairs", src + "paths.csv")
    number(sec, "smallest share of pairs with a path in a window", float(w.share_with_path.min()), "share", src + "paths.csv")
    g = p[(p.level == "window") & (p.group != "all")]
    if len(g):
        number(sec, "fewest pairs with a path in a window and target group", int(g.pairs_with_path.min()), f"of {int(g.pairs.min())}", src + "paths.csv")
    number(sec, "paths with two steps of equal largest length", int(w.soft_ties.sum()), "paths", src + "paths.csv")
    for c in S.conds:
        r = p[(p.level == "condition") & (p.group == "all") & (p.condition == c)].iloc[0]
        for col in ["d_min", "d_max", "d_q05", "d_q95", "d_median"] + (["K_d_median"] if S.kbt else []):
            number(sec, f"{col}: {c}", float(r[col]), S.kunit if col.startswith("K") else S.unit, src + "paths.csv")
        number(sec, f"part of the path length of one of n equal steps, n = median number of steps: {c}", 1 / float(r.n_median), "share", src + "paths.csv")
    for r in p[(p.level == "window")].itertuples():
        number(sec, f"median d of window {int(r.window)}: run {r.run}, group {r.group}", float(r.d_median), S.unit, src + "paths.csv")

    # why pairs have no path (primary tables of the package): an end residue without an edge in the window, or an
    # end residue in a piece of the graph that holds no residue of the other kind
    psrc = "results: <run>/paths/optimal_paths.parquet"
    nodes = node_table()
    name = lambda v: f"{nodes.domain[v]} {str(nodes.resname[v]).title() if 'resname' in nodes.columns else ''}" \
                     f"{nodes.resid[v] if 'resid' in nodes.columns else v}"                             # noqa: E731
    reasons, cases = {}, {}
    for run in S.runs:
        o = pd.read_parquet(S.results / run / "paths" / "optimal_paths.parquet")
        lost = o[~o.reachable]
        for reason, n in lost.unreachable_reason.value_counts().items():
            reasons[reason] = reasons.get(reason, 0) + int(n)
        for wdw, ow in o.groupby("window"):
            for role in ("source", "target"):
                dead = ow.groupby(role).reachable.any()
                for v in dead.index[~dead]:
                    cases.setdefault((role, name(int(v))), []).append(f"{S.label[run]} window {wdw}")
    for reason, n in sorted(reasons.items()):
        number(sec, f"pairs without a path: {reason}", n, "pairs", psrc)
    for (role, res), v in sorted(cases.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        number(sec, f"windows in which {role} {res} has no path at all: " + "; ".join(v), len(v), f"of {len(w)} windows", psrc)

    # routers
    rc, top, rr = D["routers_conditions"], D["routers_top"], D["routers_runs"]
    number(sec, "residues in the router set of at least one condition", len(top), "residues", src + "routers_top.csv")
    every = top[top.conditions_in_router_set == len(S.conds)]
    number(sec, "residues in the router set of every condition: " + ", ".join(every.residue), len(every), "residues", src + "routers_top.csv")
    for c in S.conds:
        s = rc[(rc.condition == c) & rc.in_router_set]
        number(sec, f"router set size: {c}", len(s), "residues", src + "routers_conditions.csv")
        for chain, n in s.chain.value_counts().items():
            number(sec, f"router set, residues of chain {chain}: {c}", int(n), "residues", src + "routers_conditions.csv")
        for dom, n in s.domain.value_counts().items():
            number(sec, f"router set, residues of domain {dom}: {c}", int(n), "residues", src + "routers_conditions.csv")
        number(sec, f"residues with B > 0: {c}", int((rc[rc.condition == c].B > 0).sum()), "residues", src + "routers_conditions.csv")
        for r in s.sort_values(["rank", "node"]).head(8).itertuples():
            extra = f" [{pc(r.B_run_min)}–{pc(r.B_run_max)}; in the router set of {r.runs_in_router_set} of {r.runs} runs]" if c in S.multi else ""
            number(sec, f"rank {r.rank:.0f}, {c}: {r.residue}{extra}", float(r.B), "share", src + "routers_conditions.csv")
    for run, gr in rr[rr["rank"] == 1].groupby("run", sort=False):
        number(sec, f"first rank, run {run}: " + " = ".join(gr.residue), float(gr.B.iloc[0]), "share", src + "routers_runs.csv")
    for c in S.multi:                                          # how far the runs of one condition differ
        un = rc[(rc.condition == c) & rc.in_router_set]
        widest = un.assign(spread=un.B_run_max - un.B_run_min).sort_values(["spread", "node"], ascending=[False, True]).iloc[0]
        t = rr[rr.node == widest.node].set_index("run")
        number(sec, f"router of {c} whose share differs most between its runs: {widest.residue}; B in the runs "
               + ", ".join(f"{S.label[r]} {pc(t.B[r])}" for r in S.cond_runs[c]), float(widest.B_run_max - widest.B_run_min), "share", src + "routers_runs.csv")
    if "routers_groups" in D:
        rg = D["routers_groups"]
        rg = rg[(rg.level == "condition") & rg.node.isin(every.node)]
        for r in rg.itertuples():
            number(sec, f"b to the group {r.group}, {r.condition}: {r.residue}", float(r.b), "share", src + "routers_groups.csv")

    # regions (panel b of the matrix figure)
    order, W = region_matrix(D)
    for r, row in zip(order.itertuples(), W):
        for c, v in zip(S.conds, row):
            number(sec, f"region share, {c}: {r.region}", float(v), "share", src + "regions.csv")
    reg = D["regions"]
    for c in S.multi:
        t = reg[(reg.level == "condition") & (reg.group == "all") & (reg.condition == c)]
        for r in t[t.region.isin(order.region)].itertuples():
            number(sec, f"region share, {c}, range of the runs: {r.region}", f"{pc(r.share_run_min)}–{pc(r.share_run_max)}", "%", src + "regions.csv")

    # edges
    es, ed = D["edges_summary"], D["edges"]
    for r in es[es.group == "all"].itertuples():
        who = r.run if r.level == "run" else r.condition
        for col, u in (("edges_used", "edges"), ("edges_ge_1pct", "edges"), ("top20_part", "share"), ("mean_steps", "steps")):
            number(sec, f"{col}, {r.level} {who}", float(getattr(r, col)), u, src + "edges_summary.csv")
    ec = ed[(ed.level == "condition") & (ed.group == "all")]
    for c in S.conds:
        t = ec[ec.condition == c]
        for _, r in t.sort_values("f", ascending=False).head(6).iterrows():
            extra = f" [{pc(r.f_run_min)}–{pc(r.f_run_max)}]" if c in S.multi else ""
            number(sec, f"edge share, {c}: {r.residue_i} – {r.residue_j} ({r['class']}; median length {r.len_median:.{S.nd}f}){extra}",
                   float(r.f), "share", src + "edges.csv")
        for cls, tc in t[t.f > 0].groupby("class", sort=False):
            number(sec, f"edges of class {cls} on a path: {c}", len(tc), "edges", src + "edges.csv")
            number(sec, f"mean number of steps of class {cls} on a path: {c}", float(tc.f.sum()), "steps", src + "edges.csv")
        for _, r in t.sort_values("q", ascending=False).head(3).iterrows():
            number(sec, f"{S.weakest} step of most paths, {c}: {r.residue_i} – {r.residue_j} ({r['class']}; median length {r.len_median:.{S.nd}f})",
                   float(r.q), "share", src + "edges.csv")

    # entry, exit, crossings, routes
    if "entry_exit" in D:
        ee = D["entry_exit"].fillna({"name": ""})
        for r in ee[(ee.level == "condition")].itertuples():
            number(sec, f"{r.kind} {r.name}: {r.condition}, group {r.group}".replace("  ", " "), float(r.share), "share", src + "entry_exit.csv")
        for r in ee[(ee.level == "run") & (ee.group == "all") & ee.kind.isin(["exit domain", "entry module"])].itertuples():
            number(sec, f"{r.kind} {r.name}, run {r.run}", float(r.share), "share", src + "entry_exit.csv")
        cr = D["crossings"]
        cc = cr[(cr.level == "condition") & (cr.group == "all")]
        for c in S.conds:
            number(sec, f"first crossings used: {c}", int(((cc.condition == c) & (cc.u > 0)).sum()), "contacts", src + "crossings.csv")
        for run, n in cr[(cr.level == "run") & (cr.group == "all") & (cr.u > 0)].groupby("run", sort=False).size().items():
            number(sec, f"first crossings used, run {run}", int(n), "contacts", src + "crossings.csv")
        first = cc[cc.condition == S.conds[0]].sort_values("u", ascending=False).iloc[0]
        same = cc[(cc.node_in == first.node_in) & (cc.node_out == first.node_out)].set_index("condition")
        number(sec, f"busiest first crossing of {S.conds[0]}, {first.residue_in} – {first.residue_out}: share per condition ({', '.join(S.conds)}): "
               + ", ".join(pc(same.u.get(c, 0.0)) for c in S.conds) + "; an edge in windows: "
               + ", ".join(str(int(same.windows_edge.get(c, 0))) for c in S.conds), float(first.u), "share", src + "crossings.csv")
    rt = D["routes"]
    rt = rt[(rt.level == "condition") & (rt.group == "all")]
    for c in S.conds:
        t = rt[(rt.condition == c) & (rt.share > 0)].sort_values("share", ascending=False)
        number(sec, f"routes used: {c}", len(t), "routes", src + "routes.csv")
        for r in t.head(2).itertuples():
            number(sec, f"route share, {c}: {r.route}", float(r.share), "share", src + "routes.csv")

    # differences from the reference condition
    if "condition_changes" in D:
        fc, least = D["condition_changes"], least_conditions()
        lists = {}
        for length in ("weighted", "hop"):
            s = fc[(fc.length == length) & (fc.role == "other") & (fc.conditions_change >= least)]
            lists[length] = s
            number(sec, f"residues with a change in {least} or more conditions, {length} length", len(s), "residues", src + "condition_changes.csv")
            number(sec, f"... with a gain in {least} or more, {length} length", int((s.conditions_gain >= least).sum()), "residues", src + "condition_changes.csv")
            number(sec, f"... with a loss in {least} or more, {length} length", int((s.conditions_loss >= least).sum()), "residues", src + "condition_changes.csv")
            cons = [c for c in s.columns if c.startswith("consistent_")]
            number(sec, f"... consistent changes (every window outside the reference windows), {length} length",
                   int(s[cons].to_numpy().sum()), "changes", src + "condition_changes.csv")
        both = lists["weighted"][lists["weighted"].node.isin(lists["hop"].node)]
        number(sec, "residues in both lists (weighted and hop): " + ", ".join(both.residue), len(both), "residues", src + "condition_changes.csv")
        for c in [c for c in S.conds if c != S.reference]:
            number(sec, f"residues (not end residues) with a change in {c}, weighted length",
                   int((fc[(fc.length == "weighted") & (fc.role == "other")][f"change_{slug(c)}"] != 0).sum()), "residues", src + "condition_changes.csv")

    # the checks of the summary tables
    c1 = pd.read_csv(S.summary / "checks.csv")
    number(sec, "checks inside summarize.py: passed", int(c1.passed.sum()), f"of {len(c1)}", src + "checks.csv")
    if (S.summary / "check_summary.csv").is_file():
        c2 = pd.read_csv(S.summary / "check_summary.csv")
        number(sec, "independent checks of check_summary.py: passed", int(c2.passed.sum()), f"of {len(c2)}", src + "check_summary.csv")


def facts_contacts(D):
    """Numbers of the section on contacts and weights that are not cells of its tables."""
    sec, src = "contacts", "summary: "
    rc, rr, top, h = D["routers_conditions"], D["routers_runs"], D["routers_top"], D["hop_comparison"]
    for r in h.itertuples():
        who = r.run if r.level == "run" else r.condition
        for col in ("routers_weighted", "routers_hop", "routers_common", "rho_weighted_hop", "T1", "T1_hop", "T20", "T20_hop",
                    "N_eff", "N_eff_hop", "share_h0", "h_mean"):
            number(sec, f"{col}, {r.level} {who}", float(getattr(r, col)), "", src + "hop_comparison.csv")
    for c in S.conds:
        t = scatter_points(D, c)
        upper, lower = named_routers(t)
        for k in upper + lower:
            number(sec, f"named in the scatter panel {c}: {t['name'][k]} (B {pc(t.B[k])} %, hop {pc(t.B_hop[k])} %)",
                   float(t.B[k] - t.B_hop[k]), "difference of shares", src + "routers_conditions.csv")
        s = rc[rc.condition == c]
        number(sec, f"smallest B in the router set: {c}", float(s.B[s.in_router_set].min()), "share", src + "routers_conditions.csv")
        number(sec, f"smallest B in the router set, hop: {c}", float(s.B_hop[s.in_router_set_hop].min()), "share", src + "routers_conditions.csv")
        first = s.sort_values(["rank_hop", "node"]).head(3)
        number(sec, f"first ranks of the hop graph, {c}: " + ", ".join(f"{a} ({pc(b)} %)" for a, b in zip(first.residue, first.B_hop)),
               float(first.B_hop.iloc[0]), "share", src + "routers_conditions.csv")
    every = top[top.conditions_in_router_set == len(S.conds)]
    for r in every.itertuples():
        t = rc[rc.node == r.node].set_index("condition")
        number(sec, f"{r.residue}: conditions in the hop router set", int(t.in_router_set_hop.sum()), f"of {len(S.conds)}", src + "routers_conditions.csv")
    # shuffles
    on = rr[rr.B > 0]
    number(sec, "combinations of a residue and a run with the residue on an optimal path", len(on), "combinations", src + "routers_runs.csv")
    for x, label in (("plain", "plain"), ("strat", "stratified")):
        number(sec, f"of these, B above the shuffles (p_high <= 0.05), {label} shuffle", int((on[f"{x}_p_high"] <= P_LEVEL).sum()), "combinations", src + "routers_runs.csv")
        s = rr[rr.in_router_set]
        number(sec, f"router-set residues of all runs with p_high <= 0.05, {label} shuffle", int((s[f"{x}_p_high"] <= P_LEVEL).sum()), f"of {len(s)}", src + "routers_runs.csv")
    for run, n in on.groupby("run", sort=False).size().items():
        number(sec, f"residues on an optimal path, run {run}", int(n), "residues", src + "routers_runs.csv")
    sp = D["shuffle_pairs"]
    for _, r in sp[(sp.level != "window") & (sp.group == "all")].iterrows():
        who = r.run if r.level == "run" else r.condition
        for col in ("share_p_longer_0.05", "share_p_shorter_0.05", "ratio_median"):
            number(sec, f"{col}, {r.shuffle} shuffle, {r.level} {who}", float(r[col]), "", src + "shuffle_pairs.csv")
    # removals
    k = D["knockout"]
    k = k[(k.level == "run") & (k.group == "all") & (k.runs_listed > 0)]
    number(sec, "removals (a residue on a path of a run)", len(k), "removals", src + "knockout.csv")
    number(sec, "removals after which a pair has no path", int((k.lost > 0).sum()), "removals", src + "knockout.csv")
    sets = k.merge(rr[rr.in_router_set][["run", "node"]], on=["run", "node"])
    number(sec, "removals of a residue of the router set of its run", len(sets), "removals", src + "knockout.csv")
    number(sec, "... after which a pair has no path", int((sets.lost > 0).sum()), "removals", src + "knockout.csv")
    number(sec, "largest mean added length of a removal", float(k.mean_delta.max()), S.unit, src + "knockout.csv")
    if "other_comparison" in D:
        for r in D["other_comparison"].itertuples():
            who = r.run if r.level == "run" else r.condition
            for col in ("routers_other", "common_weighted_other", "common_other_hop", "common_all_three", "rho_weighted_other", "rho_other_hop"):
                number(sec, f"{col}, {r.level} {who}", float(getattr(r, col)), "", src + "other_comparison.csv")


def facts_positions():
    """Distances in the table of positions and the decision on traces: for the caption of the maps."""
    contact, follow, traces = position_facts()
    said = []
    for what, d in (("residues in contact (first run)", contact), ("residues that follow each other in a chain", follow)):
        if len(d):
            for name, value in (("smallest", d.min()), ("90th percentile", np.percentile(d, 90)), ("largest", d.max())):
                number("paths", f"positions: distance between {what}, {name}", float(value), "units of the positions",
                       "positions and the edge table of the first run")
            said.append(f"{what} lie {d.min():.3g} to {d.max():.3g} apart")
    number("paths", "positions: chains drawn as traces (1) or residues as dots (0)", int(traces), "",
           '"map_traces" of the study file' if "map_traces" in S.rep else "decided from the two 90th percentiles")
    print("positions: " + "; ".join(said) + (": chains as traces" if traces else ": residues as dots"),
          '("map_traces" of the study file)' if "map_traces" in S.rep else '(set "map_traces" to decide yourself)')


# ------------------------------------------------------------------------------------- main
def save(fig, name):
    # no creation date in the file: the same figure gives the same file in every run
    fig.savefig(S.figures / f"{name}.pdf", facecolor="white", metadata={"CreationDate": None})
    plt.close(fig)
    print("wrote", f"{name}.pdf")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", default="study.json", help="the study file (default: study.json in this folder)")
    ap.add_argument("--no-figures", action="store_true", help="tables and numbers only")
    args = ap.parse_args()
    configure(args.config)
    plt.switch_backend("Agg")
    for d in (S.tables, S.figures, S.numbers):
        if d == S.results or S.results in d.parents:
            raise SystemExit(f"the folder {d} lies inside the folder of the package outputs {S.results}; name another "
                             'folder in the block "report" of the study file')
        if not (args.no_figures and d == S.figures):
            d.mkdir(parents=True, exist_ok=True)
    D = load()
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_colwidth", 60, "display.max_rows", 200)
    for t in all_tables(D):
        write_table(t)
        print(f"--- {t.name} ({len(t.frame)} rows)")
        print(t.frame.to_string(index=False))
    if not args.no_figures:
        save(router_region_figure(D), "paths_routers")
        if S.positions is not None:
            save(condition_maps(D), "paths_maps")
        else:
            print('no "positions" in the block "report" of the study file: the maps are left out')
        save(scatter_figure(D), "contacts_scatter")
        figure_values(D)
        if S.positions is not None and not package_maps():
            print("the repository of the package was not found (GCPATHS_CLONE): the maps of each run are left out")
    facts_paths(D)
    facts_contacts(D)
    if S.positions is not None:
        facts_positions()
    n = pd.DataFrame(NUMBERS)
    for sec, t in n.groupby("section", sort=False):
        t.drop(columns="section").to_csv(S.numbers / f"{sec}_numbers.csv", index=False)
        print(f"--- {sec}_numbers.csv: {len(t)} numbers")


if __name__ == "__main__":
    main()
