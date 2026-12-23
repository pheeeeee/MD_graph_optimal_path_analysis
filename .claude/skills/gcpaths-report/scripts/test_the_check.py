#!/usr/bin/env python
"""Test of the check of a report: change values on purpose and see whether check_report.py catches exactly those.

    python test_the_check.py [--config study.json] [--text-checks FILE] [--per-table N] [--text N]
                             [--own-tables NAME ...] [--keep]

A check that cannot fail has told you nothing (references/verification.md, step 7). This script works on a copy and
changes nothing in the study:

  1. it copies the tables as shown (<numbers>/*.csv) and the file with the numbers of the text into a work folder
     and runs check_report.py on the copy: every check has to pass;
  2. in the copy of every table that the check covers it changes one cell (--per-table N: N cells, each in a round
     of its own): the last digit of the cell is raised by 2, so "12.3" becomes "12.5" and "Gly12" becomes "Gly14";
  3. in the copy of the text checks it changes the expected value of up to --text typed numbers the same way (calls
     chk(...) and chk_range(...) whose label and expected value are plain strings; default 12, spread over the file);
  4. it runs check_report.py again and compares the failed checks with the changes.

A change is caught when a check of that table and column (for a typed number: the check with that label) fails. The
test passes when every change is caught and no other check fails. A change that is not caught names a cell or a
number that the check does not really cover: find out why before you rely on the check.

A table of your own (--own-tables NAME: the file <numbers>/NAME.csv) is tested the same way if the text checks
cover its cells: they read the table from NUMBERS, and the label of every such check starts with "NAME: row K: "
(K counted from 1) and names the column, for example chk(f"extra_contacts: row {k}: {column}", value, cell). A
changed cell may make other checks of its row fail as well (a key that the row is looked up with); they count as
caused by that change. Write these checks so that a wrong cell fails its check and does not stop the file: look a
name up with NAME.get(name, -1), not NAME[name].

Writes test_of_the_check.csv (kind, where, shown, changed_to, caught, failed_checks) into the check folder beside
the summary folder (--out for another folder) and prints the counts. Exit status 1 if a change was not caught, if
another check failed, or if the check does not pass on the unchanged copy.
"""
from __future__ import annotations

import argparse
import ast
import json
import random
import re
import shutil
import subprocess
import sys
import zlib
from pathlib import Path

import pandas as pd


def raise_last_digit(text):
    """The text with its last digit raised by 2 (8 -> 0, 9 -> 1); None if it has no digit."""
    found = list(re.finditer(r"\d", text))
    if not found:
        return None
    k = found[-1].start()
    return text[:k] + str((int(text[k]) + 2) % 10) + text[k + 1:]


def run_check(script, config, numbers, text):
    """check_report.py on a copy; returns its result table (it has to have written one)."""
    out = numbers / "check_report.csv"
    out.unlink(missing_ok=True)
    call = [sys.executable, str(script), "--config", str(config), "--numbers", str(numbers)]
    call += ["--text-checks", str(text)] if text else []
    done = subprocess.run(call, capture_output=True, text=True)
    if not out.is_file():
        raise SystemExit(f"check_report.py wrote no result table:\n{done.stderr.strip() or done.stdout.strip()}")
    t = pd.read_csv(out, dtype=str, keep_default_na=False)
    return t.assign(passed=t.passed.str.lower() == "true")


def change_tables(work, tables, round_no):
    """One cell changed in the copy of every table; returns [(table, row number, column, shown, changed to)]."""
    changes = []
    for name in tables:
        path = work / f"{name}.csv"
        t = pd.read_csv(path, dtype=str, keep_default_na=False)
        cells = [(r, c) for r in range(len(t)) for c in range(len(t.columns)) if re.search(r"\d", t.iat[r, c])]
        if not cells:
            continue
        random.Random(zlib.crc32(name.encode()) + round_no).shuffle(cells)
        r, c = cells[0]
        shown = t.iat[r, c]
        t.iat[r, c] = raise_last_digit(shown)
        t.to_csv(path, index=False)
        changes.append((name, r + 1, t.columns[c], shown, t.iat[r, c]))
    return changes


def typed_numbers(source):
    """Calls chk(label, value, "expected") and chk_range(...) whose label and expected value are plain strings:
    [(function, label, line, first byte, last byte, text of the literal)], in the order of the file."""
    found = []
    for node in ast.walk(ast.parse(source)):
        if not (isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("chk", "chk_range")
                and len(node.args) == 3 and not node.keywords):
            continue
        label, expected = node.args[0], node.args[2]
        plain = all(isinstance(x, ast.Constant) and isinstance(x.value, str) for x in (label, expected))
        if plain and expected.lineno == expected.end_lineno and re.search(r"\d", expected.value):
            found.append((node.func.id, label.value, expected.lineno, expected.col_offset, expected.end_col_offset,
                          expected.value))
    return sorted(found, key=lambda x: (x[2], x[3]))


def change_text(path, how_many):
    """The expected value of up to how_many typed numbers changed in the file; returns [(label, shown, changed to)]."""
    source = path.read_text()
    found = typed_numbers(source)
    if not found or how_many <= 0:
        return [], len(found)
    step = max(1, len(found) // how_many)
    chosen = found[::step][:how_many]
    lines, changes = source.split("\n"), []
    for function, label, line, first, last, value in sorted(chosen, key=lambda x: (x[2], x[3]), reverse=True):
        raw = lines[line - 1].encode()                                     # the offsets of ast count bytes
        literal = raw[first:last].decode()
        new = raise_last_digit(literal)
        lines[line - 1] = (raw[:first] + new.encode() + raw[last:]).decode()
        changes.append((label + (" (largest)" if function == "chk_range" else ""), value, raise_last_digit(value)))
    path.write_text("\n".join(lines))
    return changes[::-1], len(found)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", default="study.json", help="the study file (default: study.json in this folder)")
    ap.add_argument("--text-checks", help="the file with the numbers of the text (default: report/text_checks.py "
                    "beside the study file, if there is one)")
    ap.add_argument("--per-table", type=int, default=1, help="cells to change in every table, one per round (default 1)")
    ap.add_argument("--text", type=int, default=12, help="typed numbers to change (default 12)")
    ap.add_argument("--own-tables", nargs="+", default=[], help="tables of your own in the numbers folder whose "
                    "cells the text checks cover")
    ap.add_argument("--out", type=Path, help="folder for test_of_the_check.csv (default: the check folder beside the "
                    "summary folder)")
    ap.add_argument("--keep", action="store_true", help="keep the work folder with the changed copies")
    a = ap.parse_args()
    config = Path(a.config).resolve()
    cfg, root = json.loads(config.read_text()), config.parent
    numbers = (root / cfg.get("report", {}).get("numbers", "results/report")).resolve()
    summary = root / cfg.get("summary", "results/gcpaths_summary")
    stem = summary.name[:-len("_summary")] if summary.name.endswith("_summary") else summary.name
    out = (a.out or summary.parent / f"{stem}_check").resolve()
    text = Path(a.text_checks).resolve() if a.text_checks else root / "report" / "text_checks.py"
    text = text if text.is_file() else None
    script = Path(__file__).resolve().with_name("check_report.py")
    if not numbers.is_dir():
        raise SystemExit(f"no folder {numbers}: run report.py first")
    work = out / "test_of_the_check_work"
    shutil.rmtree(work, ignore_errors=True)

    def fresh():
        """A new copy of the tables as shown and of the text checks."""
        shutil.rmtree(work, ignore_errors=True)
        work.mkdir(parents=True)
        for f in numbers.glob("*.csv"):
            shutil.copyfile(f, work / f.name)
        if text:
            shutil.copyfile(text, work / "text_checks.py")
        return work / "text_checks.py" if text else None

    copy = fresh()
    base = run_check(script, config, work, copy)
    if not base.passed.all():
        raise SystemExit(f"{int((~base.passed).sum())} checks fail on the unchanged tables: make the check pass first")
    tables = [n for n in dict.fromkeys(base.check.str.split(": ", n=1).str[0]) if (work / f"{n}.csv").is_file()]
    for name in a.own_tables:
        if not (work / f"{name}.csv").is_file():
            raise SystemExit(f"--own-tables: no file {numbers / (name + '.csv')}")
        if not base.check.str.startswith(f"text: {name}: ").any():
            raise SystemExit(f"--own-tables: no text check has a label that starts with '{name}: '")
        tables.append(name)
    rows, stray = [], set()
    for k in range(max(a.per_table, 1 if text else 0)):
        copy = fresh()
        cells = change_tables(work, tables, k) if k < a.per_table else []
        typed, plain = change_text(copy, a.text) if copy and k == 0 else ([], 0)
        failed = run_check(script, config, work, copy)
        failed = failed.check[~failed.passed].tolist()
        claimed = set()
        for name, row, column, shown, new in cells:
            hits = [c for c in failed if c.startswith((f"{name}: ", f"text: {name}: ")) and f": {column}" in c]
            claimed.update(hits)
            claimed.update(c for c in failed if c.startswith(f"text: {name}: row {row}: "))    # the rest of its row
            rows.append({"kind": "table cell", "where": f"{name}, row {row}, column {column}", "shown": shown,
                         "changed_to": new, "caught": bool(hits), "failed_checks": " | ".join(hits)})
        for label, shown, new in typed:
            hits = [c for c in failed if c == f"text: {label}"]
            claimed.update(hits)
            rows.append({"kind": "number of the text", "where": label, "shown": shown, "changed_to": new,
                         "caught": bool(hits), "failed_checks": " | ".join(hits)})
        stray.update(c for c in failed if c not in claimed)
        if k == 0 and text:
            print(f"{text.name}: {plain} typed numbers with a plain label and value, {len(typed)} changed")
    if not a.keep:
        shutil.rmtree(work, ignore_errors=True)
    t = pd.DataFrame(rows, columns=["kind", "where", "shown", "changed_to", "caught", "failed_checks"])
    out.mkdir(parents=True, exist_ok=True)
    t.to_csv(out / "test_of_the_check.csv", index=False)
    missed = t[~t.caught]
    for r in missed.itertuples():
        print(f"NOT CAUGHT {r.kind}: {r.where}: {r.shown!r} changed to {r.changed_to!r}")
    for c in sorted(stray):
        print(f"FAILED WITHOUT A CHANGE: {c}" + (" (a changed value stopped the file of text checks: make its check "
                                                 "fail instead)" if c.endswith("ran to its end") else ""))
    for kind, g in t.groupby("kind", sort=False):
        print(f"{len(g)} changes of kind '{kind}', {int(g.caught.sum())} caught")
    print(f"{len(base)} checks pass on the unchanged copy; {len(t)} values changed on purpose, {int(t.caught.sum())} "
          f"caught, {len(stray)} other checks failed -> {out / 'test_of_the_check.csv'}")
    sys.exit(1 if len(missed) or stray or t.empty else 0)


if __name__ == "__main__":
    main()
