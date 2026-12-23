# Working on this repository

The repository holds two things, and a change to either has its own test.

| Part | Where | What it is |
|---|---|---|
| The package `gcpaths` | `src/gcpaths/`, `tests/`, `docs/methods.md` | the analyses: optimal paths, betweenness, shuffle tests, knockouts, domain routes |
| Tools beside the package | `router_ranking/`, `plotting/`, `tutorial/`, `demo.ipynb` | router ranking, path maps, the worked example |
| The agent skill | `.claude/skills/gcpaths-report/` | how to take a whole study from residue graphs to a verified report: instructions, scripts, templates, test cases |

Changes go into a branch and a pull request. Studies record the commit of the clone they ran with, so the history
of `main` is not rewritten.

## Changing the package

```bash
pip install ".[test]"      # or use the clone without installing: PYTHONPATH=src
python -m pytest
```

- `docs/methods.md` is the definition of every quantity. A change to what a function computes changes that page in
  the same commit, and gets an entry in `CHANGELOG.md`.
- The scripts of the skill read the output tables and the manifests of the command line. If a column, a file name
  or a manifest key changes, run the self-test of the skill as well (below).

## Changing the skill

Rules that the skill depends on:

1. **The scripts take any system.** Nothing in `scripts/` knows a protein, a chain name, a condition or a unit.
   Everything specific comes from the input tables, from `study.json` and from the optional label table.
2. **This repository is public.** No result, residue, region name, file path, account or study name of a real
   study goes into it: not into the scripts, the instructions, the examples or the test data. The test data in
   `evals/` are synthetic and derived from the tutorial.
3. **The two check scripts stay independent.** `check_summary.py` and `check_report.py` import nothing from
   `summarize.py` or `report.py` and read none of their tables except the ones they check. When a table changes,
   the check gets its own computation of the new cell, not a copy of the code that made it.
4. **The instructions follow the scripts.** A new script, option, table or key of `study.json` is entered in
   `SKILL.md` (table of stages, table of files), in `templates/README.md` (commands, keys) and on the reference
   page of its stage.
5. **Defaults name their origin.** In the table of decisions of `SKILL.md`, a default that the person who
   commissioned the workflow did not decide is marked †.

Tests, from fast to slow:

```bash
PYTHON=python bash .claude/skills/gcpaths-report/tests/selftest.sh       # about two minutes
```

- **The self-test** runs one small study with every script on the synthetic stiffness data: input tables, the
  description of the graphs, the ten commands of five runs (with 100 shuffles), the output checks, the summary and
  its recomputation, the report tables and figures, the check of the report against known answers, the test of
  that check, the audit, and a second set of shuffle classes. With `PDFLATEX` set it also compiles the report
  skeleton for a stiffness and for a correlation. It writes into a temporary folder, never into the repository,
  and stops at the first step that fails. Run it after every change to a script or a template.
- **The test cases** in `.claude/skills/gcpaths-report/evals/` give a fresh agent a request and the skill and
  compare its work with known answers. Run one of the full studies after a change to what an agent has to do or
  decide; it takes about an hour. Give the agent a copy of the skill without `evals/`, and ask it for a list of
  every place where the skill was wrong, unclear or left it to write code: that list is worth more than the
  score. `evals/README.md` describes the cases and their data.
