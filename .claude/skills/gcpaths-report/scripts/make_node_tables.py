#!/usr/bin/env python
"""nodes.csv and endpoints.csv for gcpaths, from a table of the residues and the two end sets as residue ranges.

    python make_node_tables.py --residues residues.csv \\
        --sources "A:1-3,B:1-3" --targets "S:7-8,T:7-8,U:7-8,V:7-8" --target-region "S,T,U,V" \\
        --out data/gcpaths_inputs

The residue table (.csv, .tsv or .parquet) has one row per residue of the system, in the node numbering of the edge
tables, also for residues that have no edge. Columns:

  node                 optional. If present it must be 0 to N-1 in this order; if absent the rows are numbered so
  chain or segid       the chain of the residue (one of the two; both are written)
  resid                the residue number (a text such as 100A is allowed)
  resname              optional: the residue type; the tables of the report then print "domain Res12"
  domain, part, module, node_id, and any other column: optional, see below

A selection is a comma-separated list of items CHAIN, CHAIN:RESID or CHAIN:FIRST-LAST. A range selects every residue
of the chain whose number lies in it (100A lies in 99-101); CHAIN:100A selects that one residue. Every item has to
select at least one residue.

What is written (references/inputs.md, sections 1, 3 and 4):

  nodes.csv      node, segid, resid, resname, chain, part, domain, module, and node_id if the table has one
                 part     --part COLUMN (default: the chain). The classes of the stratified shuffle: decide them with
                          describe_graphs.py before the first run
                 domain   --domain COLUMN (default: the column domain if the table has one, else the chain)
                 module   only with --target-region: for the residues of the chains named there the value of
                          --module COLUMN (default: the chain), empty for all other residues
  endpoints.csv  node, role, group, name: the sources, then the targets, each in node order
                 group    of a target: the value of --group COLUMN (default: the chain); --group none for no groups
                 name     "domain Res12"

Checks before anything is written: the node numbers; no empty chain, resid, part or domain; no source that is also
a target; with a target region every source outside it and every target inside. Existing tables are replaced only
with --overwrite: the package records the hash of both tables in every manifest, so runs made with the old tables
no longer belong to the new ones. --manifest FILE adds a record (the arguments, and the SHA-256 of the residue table
and of the two tables written) to a JSON file, for example <out>/manifest.json.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ITEM = re.compile(r"(?P<chain>[^:]+)(?::(?P<first>-?\d+\w*)(?:-(?P<last>-?\d+\w*))?)?")


def read(path):
    path = Path(path)
    if path.suffix == ".parquet":
        return pd.read_parquet(path).astype(str)
    return pd.read_csv(path, sep="\t" if path.suffix == ".tsv" else ",", dtype=str, keep_default_na=False)


def number(resid):
    """The whole number at the start of a residue number (100A -> 100); None if there is none."""
    m = re.match(r"-?\d+", str(resid))
    return int(m.group()) if m else None


def select(table, text, what):
    """Node numbers of a selection, in node order; stops with the reason if an item selects nothing."""
    chosen = np.zeros(len(table), dtype=bool)
    numbers = np.array([np.nan if number(r) is None else number(r) for r in table.resid], dtype=float)
    for item in (x.strip() for x in text.split(",") if x.strip()):
        m = ITEM.fullmatch(item)
        if not m:
            sys.exit(f"{what}: cannot read {item!r}; write CHAIN, CHAIN:RESID or CHAIN:FIRST-LAST")
        hit = (table.chain == m["chain"]).to_numpy()
        if not hit.any():
            sys.exit(f"{what}: no chain {m['chain']!r}; the chains are {list(dict.fromkeys(table.chain))}")
        if m["last"] is not None:
            lo, hi = number(m["first"]), number(m["last"])
            hit &= (numbers >= lo) & (numbers <= hi)
        elif m["first"] is not None:
            hit &= (table.resid == m["first"]).to_numpy()
        if not hit.any():
            sys.exit(f"{what}: {item!r} selects no residue")
        chosen |= hit
    if not chosen.any():
        sys.exit(f"{what}: the selection is empty")
    return np.flatnonzero(chosen)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--residues", required=True, help="table with one row per residue in node order")
    ap.add_argument("--sources", required=True, help='for example "A:1-3,B:1-3"')
    ap.add_argument("--targets", required=True, help='for example "S:7-8,T:7-8"')
    ap.add_argument("--target-region", help='chains whose residues form the target region, for example "S,T,U,V"')
    ap.add_argument("--part", help="column with the classes of the stratified shuffle (default: the chain)")
    ap.add_argument("--domain", help="column with the domains (default: domain, else the chain)")
    ap.add_argument("--module", help="column with the entry modules of the target region (default: the chain)")
    ap.add_argument("--group", help="column with the group of a target (default: the chain); none for no groups")
    ap.add_argument("--out", default="data/gcpaths_inputs", help="folder for the two tables")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--manifest", help="JSON file to which a record of what was read and written is added")
    a = ap.parse_args()

    t = read(a.residues)
    if "chain" not in t.columns and "segid" not in t.columns:
        sys.exit("the residue table needs a column chain or segid")
    if "resid" not in t.columns:
        sys.exit("the residue table needs a column resid")
    t["chain"] = t["chain"] if "chain" in t.columns else t["segid"]
    t["segid"] = t["segid"] if "segid" in t.columns else t["chain"]
    n = len(t)
    if "node" in t.columns:
        if t.node.tolist() != [str(k) for k in range(n)]:
            sys.exit("the column node of the residue table must be 0 to N-1 in this order: the rows are the nodes of "
                     "the edge tables")
    else:
        print(f"no column node: the {n} rows are numbered 0 to {n - 1} in the order of the file")
    t["node"] = np.arange(n)
    for col, given in (("part", a.part), ("domain", a.domain), ("module", a.module), ("group", a.group)):
        if given and given != "none" and given not in t.columns:
            sys.exit(f"--{col}: no column {given!r} in the residue table; it has {list(t.columns)}")
    part = t[a.part] if a.part else t["chain"]
    domain = t[a.domain] if a.domain else (t["domain"] if "domain" in t.columns else t["chain"])
    for name, values in (("chain", t.chain), ("resid", t.resid), ("part", part), ("domain", domain)):
        if (values.astype(str) == "").any():
            sys.exit(f"{int((values.astype(str) == '').sum())} residues have no {name}")

    sources, targets = select(t, a.sources, "--sources"), select(t, a.targets, "--targets")
    both = np.intersect1d(sources, targets)
    if both.size:
        sys.exit(f"{both.size} residues are a source and a target, for example node {int(both[0])}")
    module = pd.Series("", index=t.index)
    if a.target_region:
        chains = [c.strip() for c in a.target_region.split(",") if c.strip()]
        missing = [c for c in chains if c not in set(t.chain)]
        if missing:
            sys.exit(f"--target-region: no chain {missing}; the chains are {list(dict.fromkeys(t.chain))}")
        inside = t.chain.isin(chains)
        module[inside] = (t[a.module] if a.module else t["chain"])[inside]
        if (module[inside] == "").any():
            sys.exit("--module: a residue of the target region has no module")
        if inside.to_numpy()[sources].any() or not inside.to_numpy()[targets].all():
            sys.exit("with a target region every source must lie outside it and every target inside")
    elif a.module:
        sys.exit("--module needs --target-region")

    resname = t["resname"] if "resname" in t.columns else pd.Series("", index=t.index)
    nodes = pd.DataFrame({"node": t.node, "segid": t.segid, "resid": t.resid, "resname": resname, "chain": t.chain,
                          "part": part.to_numpy(), "domain": domain.to_numpy(), "module": module.to_numpy()})
    if "node_id" in t.columns:
        nodes.insert(1, "node_id", t.node_id)
    if "resname" not in t.columns:
        nodes = nodes.drop(columns="resname")
    if not a.target_region:
        nodes = nodes.drop(columns="module")
    label = [f"{d} {str(r)[:1].upper()}{str(r)[1:].lower()}{i}" if r else f"{d} {i}"
             for d, r, i in zip(domain, resname, t.resid)]
    group = pd.Series("", index=t.index) if a.group == "none" else (t[a.group] if a.group else t["chain"])
    ends = pd.DataFrame({"node": np.concatenate([sources, targets]),
                         "role": ["source"] * len(sources) + ["target"] * len(targets),
                         "group": [""] * len(sources) + [str(group[v]) for v in targets],
                         "name": [label[v] for v in np.concatenate([sources, targets])]})

    out = Path(a.out)
    for name in ("nodes.csv", "endpoints.csv"):
        if (out / name).exists() and not a.overwrite:
            sys.exit(f"{out / name} exists; give --overwrite to replace it (runs made with it no longer belong to "
                     "the new table)")
    out.mkdir(parents=True, exist_ok=True)
    nodes.to_csv(out / "nodes.csv", index=False)
    ends.to_csv(out / "endpoints.csv", index=False)

    chains = t.groupby("chain", sort=False).size()
    print(f"{n} residues in {len(chains)} chains: " + ", ".join(f"{c} {k}" for c, k in chains.items()))
    print(f"part: {part.nunique()} classes; domain: {domain.nunique()} domains" +
          (f"; target region: {int((module != '').sum())} residues in {module[module != ''].nunique()} modules"
           if a.target_region else "; no target region"))
    print(f"{len(sources)} sources: " + ", ".join(label[v] for v in sources))
    by_group = ends[ends.role == "target"].groupby("group", sort=False)["name"].agg(list)
    for g, names in by_group.items():
        print(f"{len(names)} targets" + (f" in group {g}" if g else "") + ": " + ", ".join(names))
    print(f"{len(sources) * len(targets)} pairs per window" +
          ("" if a.group == "none" else " (" + ", ".join(f"{len(sources) * len(v)} to {g}" for g, v in by_group.items()) + ")"))
    print(f"written: {out / 'nodes.csv'}, {out / 'endpoints.csv'}")
    if a.manifest:
        digest = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()                              # noqa: E731
        record = {"created": datetime.datetime.now().isoformat(timespec="seconds"), "script": Path(__file__).name,
                  "read": {"path": str(a.residues), "sha256": digest(a.residues)},
                  "written": [{"path": str(out / name), "sha256": digest(out / name)} for name in ("nodes.csv", "endpoints.csv")],
                  "arguments": {k: v for k, v in vars(a).items() if v not in (None, False) and k != "manifest"},
                  "residues": n, "sources": len(sources), "targets": len(targets)}
        m = Path(a.manifest)
        old = json.loads(m.read_text()) if m.is_file() else {}
        old.setdefault("node_tables", []).append(record)
        m.parent.mkdir(parents=True, exist_ok=True)
        m.write_text(json.dumps(old, indent=1, ensure_ascii=False) + "\n")
        print(f"record added to {a.manifest}")


if __name__ == "__main__":
    main()
