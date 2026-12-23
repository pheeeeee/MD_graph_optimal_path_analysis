# Stage 9: verification

The user's instruction for this work was: "Make no mistake." Careful writing does not deliver that; a second,
independent computation does. This page describes the checks in the order in which they are built, and what each
one protects against.

## The ladder

| Step | Check | With | Protects against |
|---|---|---|---|
| 1 | package tests, and the package's own checks inside every command | `pytest` (`running.md`) | a broken installation, the wrong package |
| 2 | input tables, manifests, consistency of the outputs | `scripts/check_outputs.py` | wrong input tables, mixed-up runs, settings that differ between runs |
| 3 | checks inside the summary script | `scripts/summarize.py` | wrong counting and averaging |
| 4 | the paths and the summary tables again, from the edge tables, with NetworkX | `scripts/check_summary.py` | an error shared by the package's outputs and the summary |
| 5 | audit: every number of the text exists in a generated file | `scripts/audit_numbers.py` | a number that was typed and never produced |
| 6 | **every table cell and every number of the text again, from the package outputs** | `scripts/check_report.py` | wrong selection or formatting in the tables, wrong transcription, a number that exists but belongs elsewhere |
| 7 | the test of the check | `scripts/test_the_check.py` | a check that cannot fail |
| 8 | compile log and a look at the pages | you | broken references, unreadable tables and figures |

Steps 1 to 4 belong to earlier stages. Steps 5 to 8 are the report's own.

## Step 5: the audit

```bash
python scripts/audit_numbers.py --tex report/sessions/*.tex --values results/report --allow 4 5 20 100 1000
```

It collects every number in the section files, outside the generated tables, and looks each one up in the generated
CSV files. `--allow` takes numbers that are not results (counts fixed by the design, constants of equations). Keep
that list short: an allowed number is allowed everywhere, so `--allow 2 3 10` makes the audit blind to every
result that is 2, 3 or 10. A date and a version number are skipped by the script and need no entry.

It is a weak check: a wrong number passes if the same digits occur anywhere, and a number written as a word ("two
thirds", "five of the six windows") is not seen. Its use is to catch a number that was typed and never produced. Do
not stop here.

Run it a second time after step 6, with `--checked results/report/check_report.csv`. This second pass is the one
that works. It lists every number of the text that no passed check expects: a number that exists in a file but was
never typed into the text checks. Type it in, or put it under `--allow` if it is a setting and not a result. A
number that a passed check expects also counts as found in the first pass, so a constant of an equation that has a
text check of its own needs no `--allow`. With two study files in one report (`adapting.md`, section 6), give both
result tables: `--checked results/report/check_report.csv results/report_b/check_report.csv`.

## Step 6: the independent check

```bash
python scripts/check_report.py        # writes results/report/check_report.csv; exit status 1 if a check fails
```

**What it does by itself.** It reads only primary files: the package's outputs per run and the input tables. It
reads neither the summary tables nor the numbers files, and it shares no function with `summarize.py` or
`report.py`: two computations that share code share their errors. It follows the stored path of every pair once,
builds window, run and condition values in its own way, and compares **every cell of every table** of the report,
read as shown, with the value it computed. A value passes when it agrees to the last digit shown. It also checks
which rows a table has and in which order, and that a table the study should have is there.

**What you add: the numbers of the text.** Every number that a sentence or a caption quotes goes into
`report/text_checks.py`, typed as a string exactly as it stands in the text, and compared with a value computed from
the objects that `check_report.py` provides (its docstring lists them: `PAIRS`, `B_RUN`, `B_COND`, the ranks and
router sets, the shuffle tests, the removals, `NAME` for residues, `share(...)`, and `EDGES[run]`, `ROOT`, `INPUTS`,
`RESULTS` for statements about the graphs and for files of your own). That includes a number that also stands in a
table. The script checks the cell; only this file checks the copy in your sentence, and a table value mistyped into
a sentence is otherwise caught by nothing but the weak audit:

```python
chk("pairs with a path, all runs", len(PAIRS), "12,345")
chk("median path length with ligand", PAIRS.d[PAIRS.condition == "ligand"].median(), "0.482")
chk_range("paths through lid Asp12 in the runs without ligand (%)",
          [100 * B_RUN[r][NAME["lid Asp12"]] for r in RUNS_OF["apo"]], "12.3–45.6")
chk("residues that share the first rank with ligand", (B_RANK_COND["ligand"] == 1).sum(), "3")
```

Rules for this file:

- **Type the expected values from the text**, never from a file. Typing them is the second transcription that
  catches a slip in the first. Write the line when you write the sentence.
- **A value passes when it agrees to the last digit shown**: `"75.4"` allows 75.35 to 75.45. A range is two checks.
  A value that lies exactly on half of its last digit (6.25 shown with one decimal) passes as 6.2 and as 6.3;
  Python prints 6.2 where a reader rounds to 6.3. Give such a value one more digit.
- **Claims are checks too, and they need an exact form.** "Every path to group g passes through residue x in
  condition c" becomes `claim(label, (share == 1.0).all())`, once per window it speaks of; "no path ..." that a
  count is 0; "the first rank is shared by A, B and C" that the set of first-ranked residues is exactly these
  three; "seven of the nine" that the count is 7. Do not write `chk(label, share, "100")` for "every": an expected
  value without decimals accepts everything from 99.5 to 100.5, and `"0"` everything below 0.5.
- **What the script hands over.** `PAIRS` has the path of every pair, its entry module, exit domain and first
  crossing; `uses_edge(a, b)` and `passes(nodes)` turn an edge or a set of residues into a column for
  `share(...)`; `CHANGES` holds the rule of a change for every residue; `rank`, `spearman`, `correlation`,
  `concentration` and `in_common` are the functions the tables use. Use them instead of rebuilding them: a third
  of a long file of text checks is otherwise code that repeats the script, with its own slips.
- **A table of your own** goes into the numbers folder as a CSV, and its cells are checked like typed numbers:
  read the table from `NUMBERS` and give every check a label that starts with the name of the file and the row,
  and names the column: `chk(f"extra_contacts: row {k}: {column}", value, cell)`, with `k` counted from 1.
  `test_the_check.py --own-tables extra_contacts` then changes its cells as well. Write these checks so that a
  wrong cell fails its check and does not stop the file (`NAME.get(name, -1)`, not `NAME[name]`).
- **Numbers of a summary and of text supplied by the user** are checked here as well.
- A number that the objects do not give (a quantity of your own) is computed in the file from `PAIRS` and the
  arrays, in a few lines. Do not read it from the summary tables: that would check a file against itself.
- A statement about the graphs (edges per window, the weight of a named contact, how many weights two runs share)
  is computed from `EDGES[run]`, the edge table with a column `length`.
- The counts of the earlier checks that the report states (`check_outputs.py`, `summarize.py`, `check_summary.py`)
  are numbers of the text as well: `chk("checks of the inputs and outputs", len(pd.read_csv(ROOT /
  "results/gcpaths_check/checks.csv")), "615")`.

What the check does not recompute: the shuffle tests and the knockouts themselves. It takes the package's p-values
and added lengths as primary data and checks how they are selected, counted and shown. Say this when you describe
the verification.

**When a check fails**, one of three things is wrong: the sentence, the computation in your check line, or the
table. Find out which. If the sentence is wrong, correct the sentence and retype the expected value from the
corrected text. Never copy a value from the output of the check into the expectation: an expectation taken from
the check's own output checks nothing.

A label is a claim too. "Paths whose second residue lies in domain X: 96" in a numbers file is true or false like
any sentence, and the audit of digits cannot tell. A statement about steps counted from a route string is a common
case: a route merges consecutive residues of one domain, so it does not count steps. Check a claim on the path
lists (`PAIRS.path`), not on a count with a plausible name.

When the text changes, the typed values change with it. Rerun the check after every edit of numbers, and after
every rerun of `report.py`.

**The counts of the check are not typed.** The report says how many values were checked. A typed count goes stale
with the next check you add, and the check cannot check its own count. `check_report.py` therefore writes its counts
as LaTeX macros into `report/tables/check_counts.tex` (`\checksall`, `\checkscells`, `\checkstext`, `\checksfailed`),
and the skeleton prints them. Compile the report after the last run of the check. With `--numbers` (a copy, step 7)
the file is not written.

## Step 7: test the check

A check that cannot fail has told you nothing. Run it once against copies with values changed on purpose:

```bash
python scripts/test_the_check.py --per-table 3      # writes <check folder>/test_of_the_check.csv
```

The script copies the tables as shown and `report/text_checks.py` into a work folder, makes sure that every check
passes there, then changes one cell in every table (three rounds with `--per-table 3`, each with other cells) and
the expected value of up to twelve typed numbers (`--text N`), runs `check_report.py` on the copy and compares the
failed checks with the changes. It passes when **every change is caught and no other check fails**. Nothing in the
study is touched.

- A change that is **not caught** names a cell or a number that the check does not really cover. Find out why
  before you rely on the check. One harmless cause: a value that lies exactly on half a unit of its last digit
  passes for both neighbours.
- The script changes only typed numbers whose label and expected value are plain strings. If most of your text
  checks are built in loops, change two or three of them by hand in a copy and run
  `python scripts/check_report.py --numbers <copy of results/report> --text-checks <copy of text_checks.py>`.
- Note in your record how many values were changed and how many were caught; the message to the user says it in
  one line.
- With a second study file (`adapting.md`, section 6) run the test for each: `CONFIG=study_b.json bash study.sh
  verify` checks and tests the tables of the second set, and the audit of the whole report then runs with the
  first study file and both result tables.

## Step 8: compile and look

- Compile until stable; the log must contain no `undefined` and no `Overfull`; no `\tofill{` is left in the text.
- Render every new page and look at it.
- Compare the figures of the notebook, if there is one, with those of the report: they must come from the same
  function.

## What to say about verification afterwards

Tell the user, in two or three lines: how many values were recomputed and from what; that deliberately wrong values
were caught; and what was *not* verified (anything taken as given, for example the package's shuffle p-values, the
input tables themselves, or columns that come straight from an input table).
