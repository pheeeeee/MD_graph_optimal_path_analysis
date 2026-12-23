#!/usr/bin/env python
"""A second set of classes for the stratified shuffle: a second study file beside the first.

    python second_classes.py --part chain [--config study.json] [--name b] [--overwrite]

The stratified shuffle of the package keeps apart the edges inside a `part` and the edges between parts, and `part`
is a column of nodes.csv, whose hash every manifest records. Another choice of classes is therefore a second set of
input tables and outputs (references/adapting.md, section 6). This script prepares it:

  <inputs>_<name>/     a copy of the input tables of the study in which only the column `part` of nodes.csv differs:
                       it takes the values of the column named with --part, a column of nodes.csv or of the label
                       table of the study (for example chain, domain, class)
  study_<name>.json    the study file again, with its own folders for the inputs, the package outputs, the summary
                       and, in the block "report", the tables, figures and numbers (each with the suffix _<name>)

It checks that the new grouping has two or more classes and is not the grouping `part` already has, that every other
column of nodes.csv and every other input table is unchanged (SHA-256), and it refuses to replace an existing second
set unless --overwrite is given. It prints the commands that follow: all ten commands of every run again (only the
outputs of the stratified shuffle differ, but every manifest has to belong to its own input tables), the checks, the
summary, the tables without figures, and the check of the report.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import shutil
import sys
from pathlib import Path

import pandas as pd


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def suffixed(path, name):
    """results/gcpaths -> results/gcpaths_b; results/gcpaths_summary -> results/gcpaths_b_summary."""
    path = str(path).rstrip("/")
    return f"{path[:-len('_summary')]}_{name}_summary" if path.endswith("_summary") else f"{path}_{name}"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", default="study.json", help="the study file (default: study.json in this folder)")
    ap.add_argument("--part", required=True, help="column of nodes.csv or of the label table that gives the new part")
    ap.add_argument("--name", default="b", help="suffix of the second set (default b)")
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()
    config = Path(a.config).resolve()
    cfg, root = json.loads(config.read_text()), config.parent
    inputs = root / cfg.get("inputs", "data/gcpaths_inputs")
    runs = [r["run"] for r in cfg["runs"]]

    nodes = pd.read_csv(inputs / "nodes.csv", dtype=str, keep_default_na=False)
    table = nodes
    if a.part not in nodes.columns:
        if not cfg.get("labels"):
            sys.exit(f"no column {a.part!r} in nodes.csv, and the study has no label table")
        table = pd.read_csv(root / cfg["labels"], dtype=str, keep_default_na=False)
        if a.part not in table.columns or len(table) != len(nodes) or table.node.tolist() != nodes.node.tolist():
            sys.exit(f"no column {a.part!r} in nodes.csv or in the label table (one row per residue, in the order "
                     "of nodes.csv)")
    new = table[a.part].astype(str)
    if (new == "").any() or new.nunique() < 2:
        sys.exit(f"the column {a.part!r} has an empty value or fewer than two classes")
    if (pd.factorize(new)[0] == pd.factorize(nodes.part)[0]).all():
        sys.exit(f"the column {a.part!r} groups the residues exactly as `part` does: nothing to compare")

    second = Path(suffixed(inputs, a.name))
    study = config.with_name(f"{config.stem}_{a.name}.json")
    for path in (second, study):
        if path.exists() and not a.overwrite:
            sys.exit(f"{path} exists; give --overwrite to replace it (outputs made from it no longer belong to it)")
    if second.exists():
        shutil.rmtree(second)
    (second).mkdir(parents=True)
    copied = {}
    for rel in ["endpoints.csv"] + [f"{run}/edges.parquet" for run in runs]:
        (second / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(inputs / rel, second / rel)
        if sha256(inputs / rel) != sha256(second / rel):
            sys.exit(f"{rel}: the copy differs from the original")
        copied[rel] = sha256(second / rel)
    changed = nodes.copy()
    changed["part"] = new.to_numpy()
    changed.to_csv(second / "nodes.csv", index=False)
    back = pd.read_csv(second / "nodes.csv", dtype=str, keep_default_na=False)
    if list(back.columns) != list(nodes.columns) or not back.drop(columns="part").equals(nodes.drop(columns="part")):
        sys.exit("nodes.csv of the second set differs from the first in more than the column part")

    out = dict(cfg)
    for key, default in (("inputs", "data/gcpaths_inputs"), ("results", "results/gcpaths"),
                         ("summary", "results/gcpaths_summary")):
        out[key] = suffixed(cfg.get(key, default), a.name)
    report = dict(cfg.get("report", {}))
    for key, default in (("tables", "report/tables"), ("figures", "report/figures"), ("numbers", "results/report")):
        report[key] = suffixed(report.get(key, default), a.name)
    out["report"] = report
    study.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    record = {"created": datetime.datetime.now().isoformat(timespec="seconds"), "script": Path(__file__).name,
              "first_set": str(inputs), "part_from_column": a.part, "classes": sorted(set(new)),
              "nodes_first": sha256(inputs / "nodes.csv"), "nodes_second": sha256(second / "nodes.csv"),
              "copied_unchanged": copied}
    (second / "manifest.json").write_text(json.dumps({"second_classes": record}, indent=1, ensure_ascii=False) + "\n")

    first = nodes.part.nunique()
    print(f"part of the first set: {first} classes; of the second set, from the column {a.part!r}: {new.nunique()} "
          f"classes ({', '.join(sorted(set(new))[:8])}{', ...' if new.nunique() > 8 else ''})")
    print(f"written: {second} ({len(runs)} edge tables and endpoints.csv unchanged, nodes.csv with the new part), {study}")
    print("next, from the study folder:")
    for line in (f"CONFIG={study.name} bash study.sh inputs",
                 f"CONFIG={study.name} bash study.sh run all          # all ten commands; only shuffle_stratified differs",
                 f"CONFIG={study.name} bash study.sh check",
                 f"CONFIG={study.name} bash study.sh summary",
                 f"CONFIG={study.name} NO_FIGURES=1 bash study.sh report",
                 f"CONFIG={study.name} TEXT_CHECKS=report/text_checks_{a.name}.py bash study.sh verify   # its own tables",
                 f"in the report: \\input{{{Path(report['tables']).name}/contacts_shuffle_pairs}} and the other shuffle "
                 "tables of the second set beside those of the first",
                 f"CHECKED_EXTRA={report['numbers']}/check_report.csv VALUES_EXTRA={report['numbers']} bash study.sh "
                 "verify   # the whole report"):
        print("  " + line)


if __name__ == "__main__":
    main()
