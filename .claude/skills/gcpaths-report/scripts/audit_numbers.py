#!/usr/bin/env python
"""Every number written in the text of a report, looked up in the files that the report scripts generated.

    python audit_numbers.py --tex report/sessions/01_paths.tex report/sessions/02_contacts.tex \
           --values results/report [--allow 4 5 20 100 1000] [--extra other.csv ...] \
           [--checked results/report/check_report.csv ...]

For each number in the LaTeX files (generated tables are read from --values, not from the .tex) the script looks for
the same number among
  - every cell and every column name of the CSV files in --values and --extra, and
  - for the files named *numbers*.csv with the columns name and value: the value as a percentage with 0 or 1 decimal
    and as a plain number with 0 to 4 decimals, and every number inside the name;
  - the numbers given with --allow: counts fixed by the design, constants of equations.
Files named check*.csv are not read: the result table of a check holds the typed numbers themselves. The argument
of \\date{...} and version numbers such as 0.1.0 are not read as numbers of the text.
It prints the numbers it cannot find, with file and line, and exits with status 1 if there are any.

With --checked (one or more result tables of check_report.py) it makes a second pass: every number of the text
must also be among the expected values of the checks that passed (column `expected`: the table cells as shown and
the numbers typed into report/text_checks.py). A number that the first pass finds and the second does not exists in
a file but was never checked: type it into the text checks. A number that a passed check expects also counts as
found in the first pass, so a constant with a text check of its own needs no --allow.

The report skeleton keeps text for two kinds of weight inside \\ifstiffness ... \\else ... \\fi. Only the branch
that is switched on (\\stiffnesstrue or \\stiffnessfalse in one of the files given) is read.

This is a weak check. A wrong number passes if the same digits occur anywhere in the generated files, and a number
written as a word ("two thirds", "five of the six windows") is not seen at all. It catches a number that was typed
and never produced. The independent check of the report (references/verification.md) is the one that matters.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

NUM = re.compile(r"(?<![\w.])[-+−]?\d[\d,]*(?:\.\d+)?")
SKIP = re.compile(r"\\(?:ref|eqref|label|input|includegraphics|nolinkurl|url|texttt|cmidrule|cite|date)(?:\[[^\]]*\])?\{[^}]*\}")
VERSION = re.compile(r"(?<![\w.])\d+(?:\.\d+){2,}(?![\w.])")                # 0.1.0, 3.9.4: not a number of the text


def norm(x):
    return x.replace("{,}", "").replace(",", "").replace("−", "-").replace("+", "").lstrip("0") or "0"


def numbers_in(text):
    return [m.rstrip(",") for m in NUM.findall(str(text))]


def pool_from(files):
    pool = set()
    for f in files:
        t = pd.read_csv(f, dtype=str, keep_default_na=False)
        for col in t.columns:
            pool.update(norm(m) for m in numbers_in(col))
            for v in t[col]:
                pool.update(norm(m) for m in numbers_in(v))
        if "numbers" in f.name and {"name", "value"} <= set(t.columns):
            for v in t["value"]:
                try:
                    x = float(v)
                except ValueError:
                    continue
                for s in (f"{100 * x:.1f}", f"{100 * x:.0f}", f"{x:.0f}", f"{x:.1f}", f"{x:.2f}", f"{x:.3f}", f"{x:.4f}"):
                    pool.add(norm(s))
    return pool


BRANCH = re.compile(r"\\ifstiffness\b(.*?)(?:\\else\b(.*?))?\\fi\b", re.S)
SWITCH = re.compile(r"^[^%\n]*\\stiffness(true|false)\b", re.M)


def lines_of(tex, stiffness):
    """The lines of a LaTeX file, with the branch of \\ifstiffness that is switched off blanked out (the line numbers
    stay). stiffness: True, False, or None if no file sets the switch (then both branches are read)."""
    text = Path(tex).read_text()
    if stiffness is not None:
        def keep(m):
            first, second = m.group(1), m.group(2) or ""
            blank = lambda t: re.sub(r"[^\n]", " ", t)                                                  # noqa: E731
            return (first + blank(second)) if stiffness else (blank(first) + second)
        text = BRANCH.sub(keep, text)
    return text.split("\n")


def clean(line):
    s = VERSION.sub(" ", SKIP.sub(" ", line))
    s = re.sub(r"\\resizebox\{[^}]*\}\{[^}]*\}", " ", s)
    s = s.replace("\\,", "").replace("{,}", ",").replace("--", " ").replace("$-$", "-").replace("$", " ")
    s = re.sub(r"[_^]\{[^}]*\}|[_^]\w", " ", s)                             # subscripts and superscripts
    s = re.sub(r"[A-Z][a-z]{2}\d+|[\w]+\d+[a-z]\w*", " ", s)             # residues such as Thr160, names with digits
    return s


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tex", nargs="+", required=True, help="LaTeX files of the text")
    ap.add_argument("--values", required=True, help="folder with the generated CSV files")
    ap.add_argument("--extra", nargs="*", default=[], help="further CSV files")
    ap.add_argument("--allow", nargs="*", default=[], help="numbers that are not results")
    ap.add_argument("--checked", nargs="+", default=[],
                    help="check_report.csv (one or more): also require every number among the expected values of "
                         "the checks that passed")
    a = ap.parse_args()

    files = sorted(f for f in Path(a.values).glob("*.csv") if not f.name.startswith("check")) + [Path(f) for f in a.extra]
    if not files:
        sys.exit(f"no CSV file in {a.values}")
    typed = {norm(x) for x in a.allow}
    for f in a.checked:
        t = pd.read_csv(f, dtype=str, keep_default_na=False)
        typed |= {norm(m) for v in t.expected[t.passed.str.lower() == "true"] for m in numbers_in(v)}
    pool = pool_from(files) | typed
    switch = [m.group(1) for tex in a.tex for m in SWITCH.finditer(Path(tex).read_text())]
    stiffness = (switch[-1] == "true") if switch else None
    bad = 0
    for tex in a.tex:
        for k, line in enumerate(lines_of(tex, stiffness), 1):
            if line.lstrip().startswith("%"):
                continue
            for m in numbers_in(clean(line)):
                if norm(m) not in pool:
                    bad += 1
                    print(f"{tex}:{k}: {m!r:10s} | {line.strip()[:110]}")
    print(f"numbers not found: {bad} (looked up in {len(files)} files)")
    unchecked = 0
    if a.checked:
        for tex in a.tex:
            for k, line in enumerate(lines_of(tex, stiffness), 1):
                if line.lstrip().startswith("%"):
                    continue
                for m in numbers_in(clean(line)):
                    if norm(m) not in typed:
                        unchecked += 1
                        print(f"not checked: {tex}:{k}: {m!r:10s} | {line.strip()[:100]}")
        print(f"numbers that no check expects: {unchecked}")
    sys.exit(1 if bad or unchecked else 0)


if __name__ == "__main__":
    main()
