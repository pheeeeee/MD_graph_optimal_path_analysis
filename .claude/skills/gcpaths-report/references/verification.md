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
| 7 | the test of the check | you | a check that cannot fail |
| 8 | compile log and a look at the pages | you | broken references, unreadable tables and figures |

Steps 1 to 4 belong to earlier stages. Steps 5 to 8 are the report's own.

## Step 5: the audit

```bash
python scripts/audit_numbers.py --tex report/sessions/*.tex --values results/report --allow 4 5 20 100 1000
```

It collects every number in the section files, outside the generated tables, and looks each one up in the generated
CSV files. `--allow` takes numbers that are not results (counts fixed by the design, constants of equations).

It is a weak check: a wrong number passes if the same digits occur anywhere, and a number written as a word ("two
thirds", "five of the six windows") is not seen. Its use is to catch a number that was typed and never produced. Do
not stop here.

Run it a second time after step 6, with `--checked results/report/check_report.csv`. It then also lists every number
of the text that no check expects: a number that exists in a file but was never typed into the text checks. Type it
in, or put it under `--allow` if it is a setting and not a result.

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

**What you add: the numbers of the text.** Every number that your sentences quote and that is not a table cell goes
into `report/text_checks.py`, typed as a string exactly as it stands in the text, and compared with a value computed
from the objects that `check_report.py` provides (its docstring lists them: `PAIRS`, `B_RUN`, `B_COND`, the ranks and
router sets, the shuffle tests, the removals, `NAME` for residues, `share(...)`):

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
- **Claims are checks too.** "Every path to group g passes through residue x in condition c" becomes one check per
  window that the share is exactly 1; "no path ..." that a count is 0; "the first rank is shared by A, B and C" that
  the set of first-ranked residues is exactly these three; "seven of the nine" that the count is 7.
- **Numbers of a summary and of text supplied by the user** are checked here as well.
- A number that the objects do not give (a quantity of your own) is computed in the file from `PAIRS` and the
  arrays, in a few lines. Do not read it from the summary tables: that would check a file against itself.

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

## Step 7: test the check

A check that cannot fail has told you nothing. Run it once against copies with values changed on purpose:

```bash
cp -r results/report /tmp/report_copy            # any scratch folder
# change about a dozen cells in different tables: a percentage, a median, a range end, a count "3 of 4", a rank,
# a p-value in brackets, a correlation; and two or three expected values in a copy of text_checks.py
python scripts/check_report.py --numbers /tmp/report_copy --text-checks /tmp/text_checks_wrong.py
```

The result must be exactly those failures and no others. If a changed value still passes, the check is too loose
there; if other checks fail, something else is wrong. Change at least one cell in every table and one typed value in
every part of the text checks: a test that leaves a third of the check untouched has tested two thirds of it. Do it
on copies, so that the report's own files stay as they are, and note in your record how many values you changed and
how many failures you got.

## Step 8: compile and look

- Compile until stable; the log must contain no `undefined` and no `Overfull`; no `\tofill{` is left in the text.
- Render every new page and look at it.
- Compare the figures of the notebook, if there is one, with those of the report: they must come from the same
  function.

## What to say about verification afterwards

Tell the user, in two or three lines: how many values were recomputed and from what; that deliberately wrong values
were caught; and what was *not* verified (anything taken as given, for example the package's shuffle p-values, the
input tables themselves, or columns that come straight from an input table).
