#!/usr/bin/env python
"""Edge table with a `gc` column for gcpaths, from a correlation, a variance, a stiffness or any other length.

    python make_gc_edges.py --edges raw.parquet --kind variance  --column var_d_A2 --out inputs/run1/edges.parquet
    python make_gc_edges.py --edges raw.csv     --kind stiffness --column k_pN_nm --temperature 300 --out ...
    python make_gc_edges.py --edges raw.parquet --kind correlation --column gc    --out ...
    python make_gc_edges.py --edges raw.csv     --kind stiffness --column k_pN_nm --out ... --verify
    python make_gc_edges.py --edges all_runs.parquet --run-column simulation --run run1 --window-column block \
           --i-column res_a --j-column res_b --kind correlation --column gcorr --renumber-windows --out ...

gcpaths has two edge lengths: -ln(gc), and 1 for every edge. To use another length, give gc = exp(-length):

    correlation   gc = the value                                  (0 < value < 1)
    variance      length = value / DIVIDE            gc = exp(-length)
    stiffness     length = KBT / value / DIVIDE      gc = exp(-length)
    length        length = value / DIVIDE            gc = exp(-length)

KBT is k_B T in units of stiffness x length. With a stiffness in pN/nm and a variance in A^2 it is 1.380649 x T[K]:
414.1947 at 300 K (the default; --temperature sets it for another temperature, --kbt for other units).
DIVIDE (default 1) is one constant for the whole study, needed only if a length is so large that exp(-length) is 0.

The input needs the columns window, node_i, node_j and the value column (.parquet, .csv or .tsv). Other names are
given with --window-column, --i-column and --j-column. A table that holds several runs is read one run at a time:
--run-column names the column with the run, --run the run to take; call the script once per run. The output has
  window, node_i, node_j   whole numbers, node_i < node_j, sorted
  gc                       what the package reads
  edge_length              the length the package gets, -ln(gc) (not for correlations; --length-name renames it).
                           Name this column under "length": {"column": ...} in study.json.
  the value column         unchanged
Checks: whole numbers in window, node_i, node_j; windows numbered 0 to K-1 (--renumber-windows maps other numbers to
them in rising order, prints the mapping, and says so when a number is missing in between: look at that before
you go on, because a missing window is then closed up without a trace in the output); no self-loop; no pair twice
in a window; every value finite and positive; 0 < gc < 1; and -ln(gc) returns the length to a relative 1e-12. The
two residues of a pair may come in either order. The script stops at the first failure and writes nothing.

--manifest FILE adds a record of the conversion (files with SHA-256, settings, ranges) to a JSON file, for example
<inputs>/manifest.json. The node table has to list every residue, also those without any edge: this script cannot
know them.

--verify writes nothing: it reads the table at --out, converts --edges again with the same settings and compares the
two row by row (the same edges in every window, gc, the length and the value column). Use it to show that an edge
table that was made earlier, or by other code, holds exactly the edges of the graph set. Exit status 1 if not.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

KB = 1.380649                       # k_B in (pN/nm) x A^2 per K: 1 J = 1e21 pN nm, 1 nm^2 = 100 A^2


def read(path):
    path = Path(path)
    if path.suffix == ".parquet":
        return pd.read_parquet(path)
    return pd.read_csv(path, sep="\t" if path.suffix == ".tsv" else ",", float_precision="round_trip")


def write(table, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".parquet":
        table.to_parquet(path, index=False)
    else:
        table.to_csv(path, index=False, sep="\t" if path.suffix == ".tsv" else ",")


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def select(edges, run_column=None, run=None, window="window", i="node_i", j="node_j"):
    """The rows of one run of a table that holds several, with the three key columns under their standard names."""
    if (run_column is None) != (run is None):
        raise ValueError("give --run-column and --run together")
    if run_column is not None:
        if run_column not in edges.columns:
            raise ValueError(f"column {run_column!r} is missing; found {list(edges.columns)}")
        names = edges[run_column].astype(str)
        if not (names == str(run)).any():
            raise ValueError(f"no row with {run_column} = {run!r}; the runs are {sorted(set(names))[:20]}")
        edges = edges[names == str(run)].drop(columns=run_column)
    renamed = {old: new for old, new in ((window, "window"), (i, "node_i"), (j, "node_j")) if old != new}
    for old, new in renamed.items():
        if old not in edges.columns:
            raise ValueError(f"column {old!r} is missing; found {list(edges.columns)}")
        if new in edges.columns:
            raise ValueError(f"the table has a column {new!r} besides {old!r}")
    return edges.rename(columns=renamed).reset_index(drop=True)


def convert(edges, kind, column, kbt=414.1947, divide=1.0, length_name="edge_length", renumber=False):
    """The output table; raises ValueError with the reason if a check fails."""
    for col in ("window", "node_i", "node_j", column):
        if col not in edges.columns:
            raise ValueError(f"column {col!r} is missing; found {list(edges.columns)}")
    if length_name in ("window", "node_i", "node_j", "gc", column):
        raise ValueError(f"the length column cannot be called {length_name!r}")
    t = edges[["window", "node_i", "node_j", column]].copy()
    for col in ("window", "node_i", "node_j"):
        v = pd.to_numeric(t[col], errors="coerce").to_numpy(dtype=float)
        if not np.isfinite(v).all() or (v != np.round(v)).any() or (v < 0).any():
            raise ValueError(f"column {col!r} must hold whole numbers that are not negative")
        t[col] = v.astype(np.int64)
    found = sorted(t.window.unique().tolist())
    if found != list(range(len(found))):
        if not renumber:
            raise ValueError(f"the windows are numbered {found[:6]}{'...' if len(found) > 6 else ''}, not 0 to "
                             f"{len(found) - 1}; give --renumber-windows to number them in rising order")
        t["window"] = t.window.map({w: k for k, w in enumerate(found)}).astype(np.int64)
        t.attrs["windows"] = found                              # the numbers of the input, in the order 0 to K-1
    lo, hi = np.minimum(t.node_i, t.node_j), np.maximum(t.node_i, t.node_j)
    t["node_i"], t["node_j"] = lo, hi
    if (t.node_i == t.node_j).any():
        raise ValueError(f"{int((t.node_i == t.node_j).sum())} edges join a node to itself")
    if t.duplicated(["window", "node_i", "node_j"]).any():
        raise ValueError(f"{int(t.duplicated(['window', 'node_i', 'node_j']).sum())} pairs occur twice in a window")
    value = t[column].to_numpy(dtype=float)
    if not np.isfinite(value).all() or (value <= 0).any():
        raise ValueError(f"column {column!r} must be finite and positive; range {np.nanmin(value)} to {np.nanmax(value)}")
    if kind == "correlation":
        gc = value
    else:
        length = (kbt / value if kind == "stiffness" else value) / divide
        t[length_name] = length
        gc = np.exp(-length)
        worst = float(np.max(np.abs(-np.log(gc) - length) / length))
        if not worst <= 1e-12:
            raise ValueError(f"-ln(gc) does not return the length (largest relative difference {worst:.2e}); "
                             f"lengths run from {length.min():.3g} to {length.max():.3g}; choose another unit or --divide")
    if not ((gc > 0) & (gc < 1)).all():
        raise ValueError(f"gc must lie strictly between 0 and 1; it runs from {gc.min():.3g} to {gc.max():.3g}"
                         + ("" if kind == "correlation" else " (use --divide for lengths above about 700)"))
    t["gc"] = gc
    cols = ["window", "node_i", "node_j", "gc"] + ([length_name] if length_name in t else []) + [column]
    out = t[list(dict.fromkeys(cols))].sort_values(["window", "node_i", "node_j"]).reset_index(drop=True)
    out.attrs["windows"] = t.attrs.get("windows")
    return out


def verify(made, again, length_name, column):
    """The differences between an existing table (made) and the conversion repeated now (again), as texts."""
    key = ["window", "node_i", "node_j"]
    for col in key + ["gc"]:
        if col not in made.columns:
            return [f"the table has no column {col!r}"]
    m = again.merge(made, on=key, how="outer", suffixes=("", "_made"), indicator=True)
    found = [f"{int((m._merge == side).sum())} edges are only in {where}" for side, where in
             (("left_only", "the raw table"), ("right_only", "the table that was made")) if (m._merge == side).any()]
    if made.duplicated(key).any():
        found.append(f"{int(made.duplicated(key).sum())} pairs occur twice in a window of the table that was made")
    both = m[m._merge == "both"]
    for col in ["gc"] + [c for c in (length_name, column) if c in again.columns and c != "gc"]:
        if f"{col}_made" not in both.columns:
            found.append(f"the table that was made has no column {col!r}")
            continue
        a, b = both[col].to_numpy(dtype=float), both[f"{col}_made"].to_numpy(dtype=float)
        off = np.abs(a - b) > 1e-12 * np.abs(a)
        if off.any():
            found.append(f"column {col!r} differs on {int(off.sum())} edges (largest relative difference "
                         f"{float(np.max(np.abs(a - b) / np.abs(a))):.2e})")
    return found


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--edges", required=True, help="input table: window, node_i, node_j and the value column")
    ap.add_argument("--kind", required=True, choices=["correlation", "variance", "stiffness", "length"])
    ap.add_argument("--column", required=True, help="name of the value column")
    ap.add_argument("--out", required=True, help="output table (.parquet, .csv or .tsv)")
    ap.add_argument("--kbt", type=float, help="k_B T in (stiffness unit) x (length unit); default 414.1947")
    ap.add_argument("--temperature", type=float, help="temperature in K, for a stiffness in pN/nm and a length in A^2")
    ap.add_argument("--divide", type=float, default=1.0, help="common divisor of all lengths (default 1)")
    ap.add_argument("--length-name", default="edge_length", help="name of the length column (default edge_length)")
    ap.add_argument("--renumber-windows", action="store_true", help="number the windows 0 to K-1 in rising order")
    ap.add_argument("--run-column", help="column that names the run, in a table that holds several runs")
    ap.add_argument("--run", help="the run to take from such a table")
    ap.add_argument("--window-column", default="window", help="name of the window column (default window)")
    ap.add_argument("--i-column", default="node_i", help="name of the column of the first residue (default node_i)")
    ap.add_argument("--j-column", default="node_j", help="name of the column of the second residue (default node_j)")
    ap.add_argument("--manifest", help="JSON file to which a record of this conversion is added")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--verify", action="store_true", help="write nothing: compare the table at --out with this conversion")
    a = ap.parse_args()
    if a.kbt is not None and a.temperature is not None:
        sys.exit("give --kbt or --temperature, not both")
    kbt = a.kbt if a.kbt is not None else (KB * a.temperature if a.temperature is not None else 414.1947)
    if Path(a.out).exists() and not (a.overwrite or a.verify):
        sys.exit(f"{a.out} exists; give --overwrite to replace it, or --verify to compare it with the raw table")
    try:
        raw = select(read(a.edges), a.run_column, a.run, a.window_column, a.i_column, a.j_column)
        t = convert(raw, a.kind, a.column, kbt, a.divide, a.length_name, a.renumber_windows)
    except ValueError as err:
        sys.exit(f"not written: {err}")
    numbers = t.attrs.get("windows")
    if numbers:
        gaps = sorted(set(range(numbers[0], numbers[-1] + 1)) - set(numbers))
        print(f"windows {numbers[0]} to {numbers[-1]} of the input are numbered 0 to {len(numbers) - 1}"
              + (f"; NOT IN THE INPUT: {gaps} (the windows after a gap move up)" if gaps else ""))
    if a.verify:
        if not Path(a.out).is_file():
            sys.exit(f"--verify: no table {a.out}")
        found = verify(read(a.out), t, a.length_name, a.column)
        for line in found:
            print("DIFFERENT:", line)
        per_window = t.groupby("window").size()
        print(f"{a.out}: {'does NOT hold' if found else 'holds'} the {len(t)} edges of {a.edges} in {per_window.size} "
              f"windows ({per_window.min()} to {per_window.max()} per window) with gc, length and value as converted now")
        sys.exit(1 if found else 0)
    write(t, a.out)
    per_window = t.groupby("window").size()
    print(f"{len(t)} edges in {per_window.size} windows ({per_window.min()} to {per_window.max()} per window), "
          f"node numbers {int(t.node_i.min())} to {int(t.node_j.max())}")
    record = {"created": datetime.datetime.now().isoformat(timespec="seconds"), "script": Path(__file__).name,
              "read": {"path": str(a.edges), "sha256": sha256(a.edges)}, "written": {"path": str(a.out), "sha256": sha256(a.out)},
              "kind": a.kind, "column": a.column, "rows": len(t), "edges_per_window": per_window.tolist(),
              **({"run": a.run, "run_column": a.run_column} if a.run_column else {}),
              **({"windows_of_the_input": numbers} if numbers else {}),
              "gc_min": float(t.gc.min()), "gc_max": float(t.gc.max())}
    if a.length_name in t:
        x = t[a.length_name]
        print(f"{a.length_name} {x.min():.6g} to {x.max():.6g}" + (f" (the values divided by {a.divide:g})" if a.divide != 1 else ""))
        record.update({"length_column": a.length_name, "length_min": float(x.min()), "length_max": float(x.max()),
                       "divide": a.divide, **({"kbt": kbt} if a.kind == "stiffness" else {})})
    print(f"gc {t.gc.min():.6g} to {t.gc.max():.6g}; written to {a.out}")
    if a.manifest:
        m = Path(a.manifest)
        old = json.loads(m.read_text()) if m.is_file() else {}
        old.setdefault("edge_tables", []).append(record)
        m.parent.mkdir(parents=True, exist_ok=True)
        m.write_text(json.dumps(old, indent=1, ensure_ascii=False) + "\n")
        print(f"record added to {a.manifest}")


if __name__ == "__main__":
    main()
