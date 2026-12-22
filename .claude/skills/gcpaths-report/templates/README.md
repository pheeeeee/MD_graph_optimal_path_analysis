# templates: what a study adds to the scripts

The scripts in `../scripts/` work for any system. A study gives them three things, and writes one more:

| You write | What it is | Start from |
|---|---|---|
| the input tables | `nodes.csv`, `endpoints.csv`, one `edges.parquet` per run | `../references/inputs.md` |
| `study.json` | the runs with their conditions, and a few settings | `study.json` here |
| a label table (optional) | classes of edges and named regions of the residues | `../references/inputs.md`, section 3 |
| the text of the report | sections, with the tables and figures the scripts write | `report/` here |

Nothing else in a study needs code of its own, unless your graphs come from a store that has to be read first.

## Layout of a study

```
<study>/
├── study.json
├── data/
│   ├── gcpaths_inputs/       nodes.csv, endpoints.csv, <run>/edges.parquet, manifest.json
│   ├── residue_labels.csv    optional: node, class, region, region_source
│   ├── windows.csv           optional: run, window, t_first_ns, t_last_ns, frames
│   └── positions.csv         optional: node, x, y, z (for the maps)
├── results/
│   ├── gcpaths/<run>/        the ten output folders of the package
│   ├── gcpaths_check/        checks.csv, reachability.csv
│   ├── gcpaths_summary/      the summary tables, checks.csv, check_summary.csv, manifest.json
│   └── report/               every report table as shown, the numbers files, check_report.csv
└── report/
    ├── report.tex, sessions/ the text
    ├── tables/, figures/     written by report.py
    └── text_checks.py        the numbers of the text, typed in for check_report.py
```

Every folder can be named otherwise in `study.json`. If the project you work in has its own layout for studies and
reports, use that layout and set the folders accordingly.

## The commands, in order

`S` stands for the folder `scripts/` of the skill. All are run from the study folder and read `study.json` there.

| Stage | Command | Writes |
|---|---|---|
| 3 Inputs | your reader, or `python S/make_gc_edges.py ...` per run | `data/gcpaths_inputs/` |
| 3 Inputs | `python S/check_outputs.py --inputs-only` | `results/gcpaths_check/checks.csv` |
| 4 Run | `bash S/run_all.sh <run> data/gcpaths_inputs results/gcpaths`, one run first, then all | `results/gcpaths/<run>/` |
| 5 Check | `python S/check_outputs.py` | `results/gcpaths_check/checks.csv` |
| 5 Check | `python S/reachability.py --results results/gcpaths --nodes ... --endpoints ... --out results/gcpaths_check/reachability.csv` | pairs with a path per window |
| 6 Summarize | `python S/summarize.py` | `results/gcpaths_summary/` |
| 6 Summarize | `python S/check_summary.py` | `results/gcpaths_summary/check_summary.csv` |
| 7 Show, 8 Write | `python S/report.py` | `report/tables/`, `report/figures/`, `results/report/` |
| 8 Write | write `report/sessions/*.tex` from those files; compile | `report/report.pdf` |
| 9 Verify | type the numbers of the text into `report/text_checks.py`; `python S/check_report.py` | `results/report/check_report.csv` |
| 9 Verify | `python S/audit_numbers.py --tex report/sessions/*.tex --values results/report` | numbers of the text that no file holds |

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
[chains]}`); `map_right`, `map_color_column` (for the maps of each run); `names` (`sources`, `targets`, `inside`,
`outside`, `weight`, `weakest`); `length_decimals`; `tex` (`{text: LaTeX}`); `chain_colors`; `chain_order`,
`domain_order`.

The file `study.json` in this folder is an example with invented names: two conditions, one of them with three
runs, a stiffness weight, a label table and positions.

## The report skeleton

`report/report.tex` and `report/sessions/` hold the sections of the report with their structure, the definitions as
equations and the captions written out. Every place to fill in is printed in red, `\tofill{...}`, with a note on
what belongs there. The skeleton compiles before any table exists: a missing table or figure is a red note.

- The definitions are written for an edge length that is a variance (a stiffness weight). For a correlation the
  length is −ln r, there is no path stiffness K, and "softest" reads "weakest".
- A table that the study has nothing for is not written by `report.py`. Delete its block from the skeleton.
- The rank tables of the appendix are one per condition: copy the block and put in the file names.
- If the project has its own report template, keep that template and copy only the session files.

## A job script

`jobs/gcpaths_array.sbatch` is a SLURM array job with one task per run, with the lines of your site left open. Use a
scheduler only when the runs are long; follow the rules of your site, and never choose a paid queue without asking.
