---
name: gcpaths-report
description: >-
  Run a complete gcpaths study on residue graphs from molecular dynamics and write it up, for any system. Covers the
  whole chain: turn per-window residue graphs (edges weighted by a generalized correlation, by a stiffness, or by any
  positive weight) into the input tables, run optimal paths, betweenness, the contacts-only (hop) comparison,
  shuffle tests, router knockouts and domain routes for every run, check the outputs, build summary tables, draw the
  figures, and write a report in which every number has been computed twice. Use this skill whenever someone asks
  to run or redo the path analysis, the optimal paths, the routers or the betweenness on a set of graphs or
  simulations, to apply "the same analysis" to new data, another protein or another edge weight, to summarize
  gcpaths outputs, or to write, extend or check the report of such an analysis, even when they only say "analyse
  these graphs and write it up" or hand over a paragraph for the report. The skill records the decisions that were
  already made, so that the work can proceed without asking the user for details.
---

# From residue graphs to a verified report

## What you are asked to deliver

Someone hands you a set of residue graphs from molecular dynamics: one or more runs, each cut into time windows,
every edge carrying a weight. They want to know how one group of residues (the *sources*) is coupled to another (the
*targets*) through the network, which residues carry that coupling, and whether those residues matter because of the
weights or only because of where the contacts are.

The deliverable is a report that a careful reader can rely on. That is a higher bar than "the commands ran":

- every number in the text and every cell of every table comes from a file that a script wrote, and
- every one of them has been computed a second time, by separate code, from the primary outputs.

The person this workflow was built for does not want to be asked for details. The decisions that came up when the
workflow was first carried out are recorded below as defaults. Use them, write down every further assumption you
make, and keep going. The few situations in which you should stop and ask are listed near the end.

**Scope.** The workflow starts from graphs: for every run and window, a list of edges with a weight. It works for any
protein or complex, any number of runs, windows and conditions. Building the graphs from trajectories is not part
of it (`references/adapting.md`, section 1).

## Read first

1. This file to the end. It is the map; the files in `references/` hold the detail for each stage and say so when
   you need them.
2. The package: `README.md` (functions, command line, input tables) and `docs/methods.md` (every definition).
3. The rules of the project you are working in: its `CLAUDE.md`, `AGENTS.md` or README, where analyses and reports
   live, how jobs are submitted, whether it has its own skill for writing or publishing reports. **Those rules win
   over the defaults in this skill**; this skill fills in whatever they leave open.
4. Any earlier study of the same kind in the project. Reuse its source and target sets, residue labels and region
   table instead of inventing new ones, and say in your README where they came from.
5. `references/adapting.md`: find your case (how many runs, replicas or not, target groups, target region, kind of
   weight). It tells you which parts of the workflow apply to your data.

## The ten stages

Work through them in order. Each stage ends in a gate: something you check before going on, because a mistake that
slips past a gate is found again only much later, in a number that does not add up. `S/` stands for `scripts/` of
this skill; from `check_outputs.py` on, every script reads `study.json` in the study folder.

| # | Stage | You produce | With | Gate before the next stage | Detail |
|---|---|---|---|---|---|
| 1 | Orient | a short list: graph set, runs, windows, conditions, package version and commit | | the package imports from where you think it does and its tests pass | `running.md` |
| 2 | Plan | a plan file with the decisions, the data and the definitions | | every choice is a default of this skill or written down as an assumption | below |
| 3 | Inputs | `nodes.csv`, `endpoints.csv`, one `edges.parquet` per run, `study.json`, a manifest | `S/make_node_tables.py`, `S/make_gc_edges.py`, or a reader of your own; `S/describe_graphs.py` | `S/check_outputs.py --inputs-only` passes; every note of `describe_graphs.py` has a line in the plan; the classes of the stratified shuffle are decided | `inputs.md` |
| 4 | Run | ten output folders per run, each with a `manifest.json` | `S/run_all.sh` | one run done and timed locally before all runs are launched | `running.md` |
| 5 | Check | a table of checks, and a table of pairs with a path per window | `S/check_outputs.py`, `S/reachability.py` | no failed check; you know why every missing path is missing, and which runs can be analysed | `running.md` |
| 6 | Summarize | summary tables per window, run and condition | `S/summarize.py`, `S/check_summary.py` | both end without a failed check | `summary-tables.md` |
| 7 | Show | figures: maps of the paths, routers and regions, weighted against contacts-only | `S/report.py` | you have looked at every rendered figure | `figures.md` |
| 8 | Write | the report: tables and figures by script, the text by you | `S/report.py`, `templates/report/` | compiles cleanly; every cross-reference resolves; no placeholder left | `report.md` |
| 9 | Verify | the numbers of the text typed into a check file; the result table of the check | `S/check_report.py`, `S/test_the_check.py`, `S/audit_numbers.py` | every check passes, and every value changed on purpose is caught | `verification.md` |
| 10 | Hand over | README or log updated, a short message to the user | | nothing published unless they asked | below |

`references/pitfalls.md` lists what went wrong or nearly went wrong before. Read its first parts before stage 3 and
the rest before stage 8; it is short.

**What the scripts do, and what is left to you.** The scripts work for any system and need no editing. They take
everything that is specific from three places: the input tables, `study.json` (the runs with their conditions and a
few settings; `templates/README.md` lists every key), and an optional label table (classes of edges, named
regions). You provide: a table of the residues and the two end sets, from which a script writes the node tables; a
reader that turns your graphs into edge tables if they are not plain edge tables already; `study.json`; the plan;
the text of the report; the file with the numbers of the text. `templates/env.sh` holds the environment and
`templates/study.sh` runs each stage with one command. If you need a table or a figure that the scripts do not
make, add a script of your own in the study that reads the summary tables. Do not edit the scripts inside the clone
of the package.

### Stage 2 in a little more detail: the plan

Write the plan before any code. It is not there to ask permission. It is there so that, later, a number in the report
can be traced back to a definition and a decision. A plan that works has these parts:

- **Purpose**: the question, in two or three sentences.
- **Decisions**: a table of each choice and where it comes from (the user's words, a default of this skill, or your
  own assumption, marked as such).
- **Data**: the graph set and how it was built, the runs with their conditions and window durations, the nodes, the
  sources and targets.
- **Edge length**: how the weight becomes a length, with its unit.
- **Analyses and settings**: which commands, which options.
- **Definitions of every summary quantity**, as formulas, and how values are averaged
  (`references/summary-tables.md` has them; copy what applies to your study).
- **Checks**: what will be compared with what, and to which tolerance.
- **Outputs**: the folder tree.
- **Revision log**: what changed after the plan was first written, and why.

If the project requires the user to confirm a plan before code is written, follow the project. Otherwise go on.

### When the request is only a part

Not every request is a whole study. "Make the edge table", "summarize these outputs", "put my paragraph into the
report", "check the numbers of section 2" each cover one or two stages.

- Do the part that was asked, with the gate of its stage, and no more. An edge table needs its checks, not a plan
  file and a report.
- Still apply the decisions below, the guards of the stages you touch, and the rule that numbers come from files.
- Without a plan or README to write into, put decisions, assumptions and open points into your message, and into a
  manifest or log beside the files you made.
- If something is missing that the part does not need (the sources and targets, when only an edge table was asked
  for), finish the part and say in one line what you need to go on.
- Keep the message as short as the task: what you made and where, what you assumed, what you need next.

## Decisions already made

Most of these came up when the workflow was first carried out and were settled by the user. The rows marked †
were added later, from tests of this skill on other data: they are defaults of the skill, not the user's word.
Treat all of them as defaults and do not stop to ask about them; list every † default that you applied among the
assumptions of your final message, so that the user can decide otherwise. The reason is given with each, so that
you can tell when a case really is different.

| Question | Default | Why |
|---|---|---|
| The weight is a correlation between 0 and 1 | give it to the package as `gc`, unchanged | the package uses −ln(gc) as the edge length |
| The weight is a stiffness k of a residue pair | edge length = the variance s² of the pair distance (k = k_B T / s²), passed as `gc = exp(−s²)` with s² in Å² | a length must be short for a stiff pair; the variance is the compliance times k_B T, and compliances of springs in a row add |
| Rescale or normalize the weights first? | no | a common factor changes no path, no share and no rank; a nonlinear rescaling would change them without a reason |
| Add or remove edges (for example between consecutive residues) | no: use the graph set as it is, state its edge rule in the report and what follows from it | the graphs are an input; changing them is a different study |
| Sources and targets | those of the earlier study of the same system, if there is one; otherwise the two sets named in the request | results are only comparable between studies on the same end sets |
| Target groups | one group per chain (or subunit) that holds targets | knockouts and entry shares are then reported per subunit and for all |
| Labels that come with the data (a node table with `part`, `domain`, `module`; groups of targets) † | use them as given; the defaults of this skill apply where the data give none. Say which classes the stratified shuffle used, and if a conclusion depends on them, run the other choice beside it and report both | whoever built the tables knows the structure, and the classes of the shuffle can change its result |
| Which runs | every run of the graph set, one at a time; a run is one simulation with all its windows | windows of one run are averaged; runs are never pooled before that |
| Conditions | replicas of the same condition form one condition (mean, and the smallest and largest run); a single run is its own condition | the spread between replicas is the only measure of how much runs differ |
| Reference condition | the condition with replicas that the others are meant to be compared with (unperturbed, wild type, control) | a share of another condition is judged against the replicas, not against their mean alone |
| Contacts only | always repeat paths, betweenness and router ranking with `--length unit` (the hop graph) | it separates what the weights add from what the contact pattern already gives |
| Shuffle tests | 1,000 shuffles, plain and stratified, seed 0, the run name as `--key`, `--check-exact 10` | enough for p-values down to 0.001; the key keeps runs independent |
| Classes of the stratified shuffle † | `part` = the chain (the default that the user confirmed in the first study), unless the table of `describe_graphs.py` shows a grouping of the residues that separates the weights clearly better; then that grouping, stated as your choice. Whenever that script prints a note on the classes, or `part` is a grouping of your own, run the other grouping as a second set (`second_classes.py`) and show both where they differ (`references/inputs.md`, section 3) | the test asks whether a result survives when the largest known difference in weight is kept, so the classes have to be that difference; and whether a conclusion depends on the classes is known only from the second result |
| Target region when the targets lie in some chains of a larger unit † | the whole unit, with the chain as module | a path that enters the unit through a chain without targets is then seen as such |
| No residue positions † | look for a structure first; if there is none, leave the maps out and say so. A layout computed from the contacts is allowed only if the text and every caption call it schematic | a picture that looks like a structure and is not one misleads |
| Nobody says how the graphs were built † | write that it is not documented, name what a reader would need, ask for it in the final message | the edge rule decides which paths exist; guessing it from the numbers is an invention |
| Two runs that share most of their weights † | keep the run under the condition it was given, do not count it as a replica, say so wherever conditions are compared, and put it first in the final message | the labels are the user's; runs that are not independent confirm nothing about each other (`references/pitfalls.md`) |
| Knockout, routes | with the weighted length; no per-pair knockout table | the per-pair table is large and not needed for the summaries |
| Router set | residues of rank 20 or better; equal values share a rank | the package's own rule; a set can therefore hold more than 20 |
| A change between conditions | a share differs by 10 percentage points or more and lies beyond every run of the reference | below that, runs of one condition differ as much |
| A run in which some window has no source–target path | leave the whole run out of the analysis, keep its files, say why in the report with numbers | run values are undefined when a window has no path; the cause is usually a graph that falls apart |
| What the report shows | two result sections (the paths; contacts or weights), one summary, an appendix | see `references/report.md` |
| Sub-optimal paths | not analysed | the package computes optimal paths only |
| Publishing (git push, Overleaf, a shared drive) | only when asked, each time | outward-facing and hard to undo |

Decisions that are *not* covered here, and that you have to make: note them in the plan as assumptions, choose the
option that changes least, and list them in your final message.

## What makes the report trustworthy

These habits are the difference between a report that is merely finished and one that is right. Each has a reason.

- **Scripts write numbers; you never type a number from memory.** `report.py` writes the tables, the figures and
  files with further numbers. Text and tables are then two views of the same files, and a rerun cannot leave them
  out of step.
- **A second computation, from the primary files.** `check_summary.py` computes the optimal paths again from the
  edge tables, without opening an output of the package, and compares the result with the summary tables.
  `check_report.py` computes every table cell again from the package outputs, without opening a summary table, and
  compares it with the cell as shown. Neither shares a function with the scripts that made the tables. The numbers
  of your text are typed into a check file as they stand in the text, so a slip made while writing is caught too.
- **Test the test.** Change values on purpose, at least one cell in every table and a dozen typed numbers, and
  confirm that exactly those fail (`test_the_check.py`). A check that cannot fail has told you nothing.
- **Words like "every", "all", "never", "only" are claims about each case.** Check each window, each run, each
  condition before you write them. "The contact is used in every condition" was wrong the first time: the contact
  existed in every window and carried no path in two conditions.
- **One simulation is one simulation.** With a single run per condition, a difference between two conditions cannot
  be separated from a difference between two runs. Say so, give the spread between replicas where there are
  replicas, and do not write "with the ligand", "with the mutation" and the like as if a trend were shown.
- **Say what limits the reading**: window durations that differ between runs, runs with other simulation settings,
  the edge rule of the graphs, missing paths, tests that are not corrected for their number, and what the graphs
  themselves show before any path is computed (runs that share their weights, one list of contacts for all runs,
  a weight that repeats).
- **Look at what you made.** Render every figure and every new page and look at it. Overlapping labels, a legend
  that hides points and a table too wide for the page are found only this way.

## Text that the user supplies

When the user gives you text for the report (a summary, a paragraph), check every statement in it against the
primary files before it goes in. A statement that holds keeps their wording; only the conventions of the report
change (number format, names, typesetting). A statement that does not hold is neither copied nor silently repaired:
put in the smallest correction that makes it true, and tell them which statement it was, what the files give, and
what you wrote. `references/report.md`, section 9, has the full procedure.

## When to stop and ask

Ask the user, once and with a concrete proposal, only when:

- there is no way to tell what the sources and targets should be (no earlier study, nothing in the request), and
  the work cannot go on without them. Propose the form: a node table, and the two sets as residue ranges;
- you were handed trajectories and no graphs: which graph construction to use is not yours to invent;
- the next step costs money or cannot be undone: a paid compute queue, deleting, moving or overwriting data that you
  did not create, publishing anything;
- the data contradict the premise of the task after you have diagnosed it (for example most windows have no path
  at all, or the weights take so few values that paths are not unique). Report what you found and propose what to
  do; do not quietly change the task.

Everything else: decide, write the decision down, continue.

## Stage 10: what to hand over

- The project's record (README or log): inputs with repository, commit and date; what was run; where the results
  are; the main findings in a few sentences; corrections made on the way; the layout of new folders. If the
  project has neither, write a `LOG.md` in the study folder.
- A message to the user that leads with what they asked for: what was written and where the PDF or report file is;
  the main results in a few bullets; anything in their data that limits these results and that they may not know
  (a run that is not independent, a weight at a limit); how it was verified, in two lines; what could not be
  verified; the assumptions you made; what is waiting for their decision. Keep it short. Do not publish; offer to.

## Files of this skill

| Path | Use it when |
|---|---|
| `references/adapting.md` | before the plan: which parts apply to your runs, windows, ends and weights; what is left out when |
| `references/inputs.md` | stage 3: the three input tables, turning a weight into `gc`, what a path length means, labels, sources and targets, `study.json` |
| `references/running.md` | stages 1, 4, 5: environment and guards, the ten commands, timing, job scheduler, outputs, output checks, missing paths |
| `references/summary-tables.md` | stage 6: definitions of every summary quantity, averaging, the list of tables, the checks |
| `references/figures.md` | stage 7: which figures, positions and view, how to judge them |
| `references/report.md` | stage 8: structure of the report, what each part contains, writing rules, LaTeX practice, text from the user |
| `references/verification.md` | stage 9: the independent check, the numbers of the text, the audit, testing the test |
| `references/pitfalls.md` | before stages 3, 6 and 8: what went wrong before, and how to avoid it |
| `scripts/make_node_tables.py` | stage 3: `nodes.csv` and `endpoints.csv` from a table of the residues and the end sets as residue ranges |
| `scripts/make_gc_edges.py` | stage 3: an edge table with a correlation, a variance or a stiffness into the table the package reads; `--verify` compares an existing table with the raw one |
| `scripts/describe_graphs.py` | stage 3: the graphs in numbers before any run, the classes of the stratified shuffle, the contacts that separate the conditions, and notes on what limits the study |
| `scripts/second_classes.py` | stage 3: a second set of input tables and a second study file for another choice of shuffle classes |
| `scripts/run_all.sh` | stage 4: the ten commands of one run, restartable, with the guards |
| `scripts/check_outputs.py` | stages 3 and 5: checks of the input tables, the manifests and the consistency of the outputs |
| `scripts/reachability.py` | stage 5: pairs with and without a path per window, with the reason and the residues concerned |
| `scripts/summarize.py`, `scripts/check_summary.py` | stage 6: the summary tables, and their recomputation from the edge tables |
| `scripts/report.py` | stages 7 and 8: every table and figure of the report, and files of further numbers |
| `scripts/check_report.py` | stage 9: every table cell and every typed number of the text, recomputed from the package outputs |
| `scripts/test_the_check.py` | stage 9: changes values in copies of the tables and of the text checks and confirms that the check catches them |
| `scripts/audit_numbers.py` | stage 9: looks up every number of the report text in the generated files and among the checked values |
| `templates/` | `study.json` with every key explained, the layout of a study, `env.sh` and `study.sh` (the environment, and one command per stage), LaTeX skeletons of the report sections, a job script; start with its `README.md` |
| `evals/`, `tests/` | never while doing a study: test cases and a self-test for whoever changes this skill (`CONTRIBUTING.md` of the repository) |
