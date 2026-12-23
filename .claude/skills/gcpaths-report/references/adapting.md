# Adapting to the data

The scripts and the report skeleton take any system. What changes with the data is which parts apply, and what the
report may say. Find your case in each of the lists below before you write the plan.

## Contents

1. Where the workflow starts
2. Runs and conditions
3. Windows
4. Sources, targets and the target region
5. Weights
6. Systems, sizes and several graph sets
7. What the scripts leave out, and when

## 1. Where the workflow starts

The workflow starts from residue graphs: for every run, every time window, a list of edges with a weight. Building
those graphs from trajectories (which atoms count as a contact, how long a window is, how a correlation or a
variance is computed) is a study of its own and is not part of this skill. If you are handed trajectories and no
graphs, say so and ask which graph construction to use; do not invent one.

What the graphs must provide: the same residues in every run of a study (one node table), windows numbered 0 to
K−1 in every run, and a positive weight on every edge. Write into the report how the graphs were built, in the
words of whoever built them: the edge rule decides which paths exist at all. If nobody says how they were built,
write that the construction is not documented, name what a reader would need (what counts as a contact, how the
weight is estimated, how many frames a window has), and ask for it in the final message. Do not guess it from
the numbers.

## 2. Runs and conditions

A run is one simulation. A condition is a set of runs that were simulated the same way. `study.json` assigns the
runs to conditions; the tables follow.

| Your runs | In `study.json` | What the tables give | What the text may say |
|---|---|---|---|
| one run | one run, no condition | one row per table; no range | a description of that run and of how its windows differ; nothing about reproducibility |
| several runs, each simulated differently | one condition per run | one row per run; no range; no table of changes | differences between runs, as differences between runs |
| replicas of one condition, single runs of the others | `reference_condition`: the condition with replicas | a range row under the reference; the table of changes | how far the replicas differ; which shares of a single run lie outside the replicas |
| replicas of every condition | `reference_condition`: the control or wild type | a range row under every condition; the table of changes | a change holds when all runs of a condition lie beyond all reference runs; still no test |
| conditions with an order (a force, a concentration) | `condition_values` | a rank correlation ρ in the table of changes | ρ describes; with few conditions it takes few values |

- The spread between replicas is the only measure of how much runs differ. Without replicas there is none, and the
  report says so in its limits.
- A condition value is the mean of its runs, never a pool of their windows. Quantiles of path lengths are the one
  exception: they are taken over the pairs of all windows of the condition together.
- The rule for a change (`summary-tables.md`, section 4) needs a reference with two or more runs. With replicas in
  the other condition as well, every one of its runs has to lie beyond every reference run.
- That rule is defined for shares. A difference in path length is stated through the run medians, which the table
  of path lengths gives as a range under each condition with several runs: say whether the run medians of a
  condition lie beyond those of every reference run, and by how much.
- In the table of changes a residue is listed when its share changes in two or more conditions. With a single other
  condition it is listed when it changes there.
- Runs that had to be left out (a window without any path) stay out of `study.json`. Their files are kept.

## 3. Windows

| Your windows | What happens |
|---|---|
| one window per run | the run value is the window value; the columns for window medians repeat the median; "consistent" in the table of changes compares single values |
| runs with different numbers of windows | supported; each run is averaged over its own windows; per-window columns are empty beyond the last window of a run |
| windows of different duration | supported by the scripts, and a limit of the reading: a variance grows with the time over which it is measured, so lengths of different windows are not on one scale. Give the durations in a window table and in the report |
| a window in which no pair has a path | `summarize.py` stops. Leave the run out (`running.md`, section 6) |
| a window in which one target group has no pair with a path | supported; that window is left out of the run value of that group, and `numbers.csv` counts such cases. Say it in the report |

## 4. Sources, targets and the target region

| Your ends | In the input tables | Tables that are left out |
|---|---|---|
| targets in several chains or subunits | `group` = the chain, for every target | none |
| one set of targets | `group` empty for every target | per-group tables (`paths_groups`, `paths_entry_own`, the `b` columns) |
| a single source, or a single target | as it is | nothing; that residue has no router share of its own (it is an end of every pair) |
| sources in one part of the structure, targets in another | `module` filled for every residue of the part that holds the targets (the chain, or a finer unit), empty elsewhere | none |
| sources and targets in the same chain or domain | `module` empty or absent | entry, exit and first crossings (`paths_entry`, `paths_entry_own`, `paths_crossings`) |

- With a target region, every source must lie outside it and every target inside it; the package requires this.
  `module_groups` in `study.json` adds entry shares for several modules together (for example the two chains of a
  dimer).
- When the targets lie in some chains of a larger unit, the target region is the whole unit, with the chain as
  module. A path that enters the unit through a chain without targets is then seen as such; with only the target
  chains as region it would be counted as still outside. Say in the plan that this is your choice.
- Without a target region, routes and region shares still describe where the paths run. Choose `domain` fine
  enough to say something: subdomains or secondary-structure elements, when the whole protein is one domain.
- The classes of edges come from a class of every residue (column `class`, else `part`). Choose the classes so that
  they follow the way a path has to travel: the part with the sources, each interface in between, the part with
  the targets. `edge_classes` renames or merges them.
- Few pairs make coarse numbers. With 6 pairs a share moves in steps of 17 %, and a 5 % quantile is a single pair.
  Give the number of pairs wherever a share is quoted, and prefer counts ("4 of 6 pairs") to percentages.
- If nothing says what the sources and targets are, ask (SKILL.md, "When to stop and ask"). Everything else in this
  list you decide.

## 5. Weights

| The edge carries | Length | `study.json`, block `length` | In the report |
|---|---|---|---|
| a correlation r, 0 < r < 1 | −ln r | nothing, or `unit` | no path stiffness; exp(−d) is the product of the correlations along a path; "weakest step" = the smallest r |
| a variance s² of a pair distance | s² | `column`, `unit`, `kbt`, `stiffness_unit` | K = k_B T / d, a nominal stiffness; "softest step" |
| a stiffness k | k_B T / k | the same | the same |
| a contact frequency p, 0 < p < 1 | −ln p | nothing | "longest step" = the rarest contact; say that the length is a choice |
| another quantity | a length that is positive, small for a strong edge, and meaningful as a sum along a path | `column`, `unit` | state the choice and its reason; it is an assumption of the study |

- The summary needs **one optimal path per pair**. Real-valued weights give that. Weights that take few values
  (counts, a few levels, all edges equal) give ties, and `summarize.py` stops at its check of unique paths. Then
  only the package's own tables can be reported: they count tied paths exactly (`betweenness`, `routes`).
- Unweighted graphs are the hop graph. They have no weighted analysis to compare with; this workflow does not
  apply to them.
- A common factor on all weights changes no path and no share. Do not rescale (`inputs.md`, section 2).

## 6. Systems, sizes and several graph sets

- **One node table per study.** The scripts read one `nodes.csv` and one `endpoints.csv` for all runs. Runs whose
  residues differ (another construct, a deletion, another complex) are separate studies, each with its own
  `study.json`. Compare them in the text through residue names, and only for residues that both have.
- **Size.** The time of a run grows with windows × pairs × shuffles. Time one run before all. If 1,000 shuffles are
  out of reach, lower the number for every run alike, state it, and remember that the smallest p-value is
  1 / (shuffles + 1).
- **Two weights on the same contacts** (for example a correlation and a stiffness from the same windows): run one
  study per weight, and give the router shares of the second to the first as `other_routers`. Verify first that the
  two graph sets have the same edges.
- **A mutant against the wild type**, with the same residues but one changed: one study, two conditions; the residue
  keeps its node, and its name in the tables is that of the node table. Say in the report which residue differs.
- **A second set of classes for the stratified shuffle.** `part` stands in `nodes.csv`, and every manifest records
  the hash of that file, so a second choice is a second study file beside the first. Run it whenever
  `describe_graphs.py` printed a note of the kind `classes`, and whenever `part` is a grouping of your own: you
  cannot know whether a conclusion depends on the classes without the second result, and where it does, the report
  shows both.
  1. `python scripts/second_classes.py --part chain` (or another column of `nodes.csv` or of the label table)
     writes `data/gcpaths_inputs_b/`, a copy of the input tables in which only `part` differs, and `study_b.json`
     with folders of its own, and prints the commands that follow;
  2. `CONFIG=study_b.json bash study.sh inputs`, `run all`, `check`, `summary`: all ten commands again for every
     run. Only the outputs of `shuffle_stratified` differ, but every manifest has to belong to its own input
     tables. The logs and the check folder carry the name of the second set and do not replace the first;
  3. `CONFIG=study_b.json NO_FIGURES=1 bash study.sh report`, then the numbers of the second set that the text
     quotes into `report/text_checks_b.py`, and `CONFIG=study_b.json TEXT_CHECKS=report/text_checks_b.py bash
     study.sh verify`, which checks the tables of the second set;
  4. in the report, the shuffle tables of the second set beside those of the first where they differ
     (`\input{tables_b/contacts_shuffle_pairs}`), with one sentence on what the two classes are in each. The
     counts of the second check are in `tables_b/check_counts.tex` under the same macro names: print them inside
     a group, `{\input{tables_b/check_counts.tex}\checksall}`;
  5. the audit of the whole report with both sets: `CHECKED_EXTRA=results/report_b/check_report.csv
     VALUES_EXTRA=results/report_b bash study.sh verify`.

## 7. What the scripts leave out, and when

| Missing in the study | Not written |
|---|---|
| target groups | `routers_groups.csv`; tables `paths_groups`, `paths_entry_own`; the `b` columns of the rank tables |
| target region (`module`) | `entry_exit.csv`, `crossings.csv`; tables `paths_entry`, `paths_entry_own`, `paths_crossings` |
| reference condition | `condition_changes.csv`; table `paths_changes` |
| another weight | `other_comparison.csv`; table `contacts_other`; the last columns of the rank tables |
| named regions | table `app_regions`; region rows of the matrix figure |
| positions | figures `paths_maps`, `app_paths_runs`, `app_routers_runs` |
| stiffness (`kbt`) | the K columns |
| window table | times and frames in `app_windows` |

Delete the blocks of the report skeleton that belong to tables that are not written, and the sentences that point
to them. The report states what the study did not have, once, in its definitions.
