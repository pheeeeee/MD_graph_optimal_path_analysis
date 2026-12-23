# templates: what a study adds to the scripts

The scripts in `../scripts/` work for any system. A study gives them the things below.

| You provide | What it is | With |
|---|---|---|
| a table of the residues | one row per residue in the node numbering of the graphs: chain, residue number, residue type, domain | from whoever built the graphs, or from the structure |
| the two end sets | sources and targets as residue ranges | the request, or an earlier study |
| `nodes.csv`, `endpoints.csv` | the node tables of the package | `../scripts/make_node_tables.py` |
| one `edges.parquet` per run | the edge tables of the package | `../scripts/make_gc_edges.py`, or a reader of your own for a graph store with another layout |
| a label table (optional) | classes of edges and named regions of the residues | a few lines of your own (`../references/inputs.md`, section 3) |
| `study.json` | the runs with their conditions, and a few settings | `study.json` here |
| `env.sh`, `study.sh` | the environment of the study, and one command per stage | the two files here |
| the text of the report | sections, with the tables and figures the scripts write | `report/` here |
| `report/text_checks.py` | every number of the text, typed in for the check | `../references/verification.md`, step 6 |

Code of your own is needed for three things only: a residue table or a label table that does not exist yet, a graph
store that is not a plain edge table, and a table, figure or number that the scripts do not make. Keep such code in
`scripts/` of the study, never in the clone.

## Layout of a study

```
<study>/
├── study.json, env.sh, study.sh
├── scripts/                  your own: the commands that make the input tables, anything the skill does not have
├── data/
│   ├── gcpaths_inputs/       nodes.csv, endpoints.csv, <run>/edges.parquet, manifest.json
│   ├── residue_labels.csv    optional: node, class, region, region_source
│   ├── windows.csv           optional: run, window, t_first_ns, t_last_ns, frames
│   └── positions.csv         optional: node, x, y, z (for the maps)
├── results/
│   ├── gcpaths/<run>/        the ten output folders of the package
│   ├── gcpaths_check/        checks_inputs.csv, checks.csv, notes.csv, graph_*.csv, reachability.csv,
│   │                         test_of_the_check.csv
│   ├── gcpaths_summary/      the summary tables, checks.csv, check_summary.csv, manifest.json
│   └── report/               every report table as shown, the numbers files, check_report.csv
├── report/
│   ├── report.tex, sessions/ the text
│   ├── tables/, figures/     written by report.py; tables/check_counts.tex by check_report.py
│   └── text_checks.py        the numbers of the text, typed in for check_report.py
├── logs/                     the output of every stage
└── .cache/                   temporary files, caches, generated fonts (env.sh); can be deleted
```

`<study>` is the folder that holds `study.json`. In a project without rules of its own that is the project folder
itself, or a subfolder you name in the plan. Every folder can be named otherwise in `study.json`. If the project
you work in has its own layout for studies and reports, use that layout and set the folders accordingly.

## The commands, in order

`S` stands for the folder `scripts/` of the skill (`env.sh` sets it). All commands are run from the study folder
and read `study.json` there. `study.sh` runs the commands of a stage in this order and stops at the first failure;
the right column gives its stage.

| Stage | Command | Writes | `study.sh` |
|---|---|---|---|
| 3 Inputs | `python $S/make_node_tables.py --residues ... --sources ... --targets ...` | `data/gcpaths_inputs/nodes.csv`, `endpoints.csv` | yours |
| 3 Inputs | `python $S/make_gc_edges.py ...` per run (then once more with `--verify`), or your reader. One table for all runs: `--run-column`, `--run` and the column names | `data/gcpaths_inputs/<run>/edges.parquet` | yours |
| 3 Inputs | `python $S/check_outputs.py --inputs-only` | `results/gcpaths_check/checks_inputs.csv` | `inputs` |
| 3 Inputs | `python $S/describe_graphs.py` | `results/gcpaths_check/graph_*.csv`: the graphs in numbers, the notes | `inputs` |
| 3 Inputs | `python $S/second_classes.py --part <column>`, when the classes of the stratified shuffle are a choice | `data/gcpaths_inputs_b/`, `study_b.json`: a second set, run with `CONFIG=study_b.json` | yours |
| 4 Run | `bash $S/run_all.sh <run> data/gcpaths_inputs results/gcpaths`, one run first, then all | `results/gcpaths/<run>/` | `run <run>`, `run all` |
| 5 Check | `python $S/check_outputs.py` (`--runs <run>` after the first run) | `results/gcpaths_check/checks.csv`, `notes.csv` | `check` |
| 5 Check | `python $S/reachability.py --results results/gcpaths --nodes ... --endpoints ... --out results/gcpaths_check/reachability.csv` | pairs with a path per window | `check` |
| 6 Summarize | `python $S/summarize.py` (`--overwrite` when the tables exist) | `results/gcpaths_summary/` | `summary` |
| 6 Summarize | `python $S/check_summary.py` | `results/gcpaths_summary/check_summary.csv` | `summary` |
| 7 Show, 8 Write | `python $S/report.py` | `report/tables/`, `report/figures/`, `results/report/` | `report` |
| 8 Write | write `report/sessions/*.tex` from those files; compile | `report/report.pdf` | `report` |
| 9 Verify | type the numbers of the text into `report/text_checks.py`; `python $S/check_report.py` | `results/report/check_report.csv`, `report/tables/check_counts.tex` | `verify` |
| 9 Verify | `python $S/test_the_check.py --per-table 3` | `results/gcpaths_check/test_of_the_check.csv` | `verify` |
| 9 Verify | `python $S/audit_numbers.py --tex report/report.tex report/sessions/*.tex --values results/report --allow ... --checked results/report/check_report.csv` | numbers of the text that no file holds or no check expects | `verify` |
| 9 Verify | compile again | the report with the counts of the check | `verify` |

The numbers of the skeleton that are settings and not results, for `--allow` (`ALLOW="..."` with `study.sh`):
1,000 and 1,001 (shuffles), 0.001 (the smallest p), 0.05 (the level), 5 and 95 (the quantiles), 10 (percentage
points of a change), 20 (the size of a router set), 100, and with a stiffness 414.1947 (k_B T at 300 K). Every
allowed number is allowed everywhere in the text, so add as few as you can.

`study.sh` takes its settings as environment variables; its header lists them (`CONFIG`, `TEXT_CHECKS`,
`NO_FIGURES`, `ALLOW`, `CHECKED_EXTRA`, `VALUES_EXTRA`, `OWN_TABLES`). `env.sh` has five values to set, among them
the commit and the version of the package that the plan records.

## study.json

Only `runs` is required. Paths are relative to the folder of the file.

| Key | Meaning | Default |
|---|---|---|
| `inputs`, `results`, `summary` | folders of the input tables, of the package outputs, of the summary tables | `data/gcpaths_inputs`, `results/gcpaths`, `results/gcpaths_summary` |
| `runs` | `[{"run": folder name, "condition": name, "label": name printed in tables}]`, in the order of the tables | condition and label: the run name |
| `conditions` | the conditions in the order of the tables | order of first appearance |
| `reference_condition` | the condition that the others are compared with; it needs two or more runs | none: no table of changes |
| `condition_values` | `{condition: number}` when the conditions are ordered (a force, a concentration) | none: no rank correlation |
| `length` | `column`: the raw length column of the edge tables; `unit`; `kbt`: k_B T in stiffness × length units, only if the length is a variance; `stiffness_unit` | the length is −ln gc; no stiffness |
| `labels` | table `node, [node_id, chain, class, region, region_source]`, one row per residue | the same columns of `nodes.csv`, if present |
| `class_order` | order of the node classes in the names of the edge classes | order in `nodes.csv` |
| `edge_classes` | `{name: [classes]}` to rename or merge classes of edges | "inside X", "X–Y" |
| `module_groups` | `{name: [modules]}`: entry shares of several modules together | none |
| `windows` | table `run, window, [t_first_ns, t_last_ns, frames]` | none |
| `other_routers` | `{"file": table run, node, share; "label": name}`: router shares of another weight on the same contacts | none |
| `top` | size of a router set; the rank that the router ranking was run with | 20 |
| `min_change` | smallest difference of a share that counts as a change | 0.10 |
| `report` | folders, positions, words and orders for the tables and figures; see the docstring of `scripts/report.py` | |

In the block `report`: `tables`, `figures`, `numbers` (folders); `positions`; `view` (`{"left": [chains], "right":
[chains]}`); `map_right`, `map_color_column` (for the maps of each run); `map_traces` (`true` or `false`; default:
decided from the positions); `names` (`sources`, `targets`, `inside`, `outside`, `weight`, `weakest`, and
`inside_residue`, `outside_residue` for the heads of the two residue columns of the first crossings);
`length_decimals` (decimals of a path length in the tables: 3 by default, which suits variances; 2 reads better for
sums of −ln r); `positions_unit`, `map_scale_bar`; `tex` (`{text: LaTeX}`); `chain_colors`; `chain_order`,
`domain_order`.

`names.inside` and `names.outside` are used inside sentences and table heads ("Entry into `<inside>` through"):
give them as noun phrases that read well there ("the small subunits", not "S/T/U/V").

The file `study.json` in this folder is an example with invented names: two conditions, one of them with three
runs, a stiffness weight, a label table and positions.

## The report skeleton

`report/report.tex` and `report/sessions/` hold the sections of the report with their structure, the definitions as
equations and the captions written out. Every place to fill in is printed in red, `\tofill{...}`, with a note on
what belongs there. The skeleton compiles before any table exists: a missing table or figure is a red note.

- The kind of weight is one switch in `report/report.tex`: `\stiffnesstrue` for an edge length that is a variance
  (a stiffness weight, with a path stiffness K), `\stiffnessfalse` for −ln of a correlation (no K, no unit,
  "weakest" for "softest"). Definitions, captions and limits follow it. For another kind of length, start from
  the correlation branch and rewrite the definition.
- A table that the study has nothing for is not written by `report.py`. Delete its block from the skeleton.
- The counts of the check of the report are printed from `tables/check_counts.tex`, which `check_report.py` writes.
  Until it has run, the skeleton prints a red note in their place.
- The rank tables of the appendix are one per condition: copy the block, put in the file names, and separate the
  tables with `\clearpage`.
- If the project has its own report template, keep that template and copy the session files, and into its preamble
  the helper macros of `report/report.tex` (`\tofill`, `\tablefile`, `\figurefile`, and the lines that read
  `tables/check_counts.tex`).

## A job script

`jobs/gcpaths_array.sbatch` is a SLURM array job with one task per run, with the lines of your site left open. Use a
scheduler only when the runs are long; follow the rules of your site, and never choose a paid queue without asking.
