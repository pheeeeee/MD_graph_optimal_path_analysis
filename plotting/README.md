# Path maps

`path_maps.py` draws the optimal source–target paths and the routers of a run on a 2D view of its residue graph,
one panel per run, several runs side by side on one common scale. It uses the `gcpaths` package of this repository
(`../src`, found automatically) and does not change it; it needs matplotlib, and MDAnalysis for the `positions`
command.

| Map | What it shows |
|---|---|
| `path_usage.png` | contacts present in at least half of the windows (gray), residues colored by a node label (default `region`), and every edge used by optimal paths in ink, its width proportional to its usage (5 pt = used by every path); sources ★, targets ◇. `edge_usage.csv` holds the numbers behind it. |
| `router_map.png` | the same graph with the paths faded, and the routers of a router table ([router_ranking](../router_ranking/README.md)) as circles of area 8 + 55 B pt², colored by the node label; `--label-top K` writes the residue id of the routers ranked ≤ K. |

## Command line

```bash
# node positions: mean Cα positions over the trajectory frames START:STOP:STEP (MDAnalysis)
python plotting/path_maps.py positions --topology top.pdb --trajectory traj.xtc --nodes nodes.csv --out maps \
    [--start S] [--stop E] [--step 10] [--no-align]
# path usage map
python plotting/path_maps.py paths --edges edges.parquet --nodes nodes.csv --endpoints endpoints.csv \
    --positions maps/positions.csv --out maps
# router map
python plotting/path_maps.py routers --edges edges.parquet --nodes nodes.csv --endpoints endpoints.csv \
    --positions maps/positions.csv --routers routers/top_routers.csv --out maps [--label-top 3]
# several runs: one panel per row of runs.csv (title, edges, nodes, endpoints, positions [, routers])
python plotting/path_maps.py paths --runs runs.csv --ncols 4 --out maps
```

Inputs are the tables of the `gcpaths` commands ([README](../README.md#input-tables-parquet-csv-or-tsv)) and a
positions table `node, x, y, z`; relative paths in `runs.csv` are taken from its folder. Every command writes a
manifest named after its output (`positions.manifest.json`, `path_usage.manifest.json`,
`router_map.manifest.json`: parameters, configuration hash, SHA-256 of this script, the inputs and the outputs,
versions), so all maps can share one folder, and refuses to overwrite earlier outputs unless given `--overwrite`.

| Option | Meaning |
|---|---|
| `--up x,y,z` | direction that points up on the screen (default: from the centroid of the targets to that of the sources) |
| `--right x,y,z` or `A,B>C,D` | direction to the right, made perpendicular to `--up`; `A,B>C,D` = from the chains (`segid`) holding the targets of groups A, B to the chains holding the targets of groups C, D (default: the direction of largest spread) |
| `--color-column` | node column that colors the residues (default `region` when present) |
| `--colors` | colors of the labels, e.g. `TCR=#2a78d6,CD3=#b0242b` (needed for more than three labels) |
| `--length` | `neg_ln_gc` (GC-weighted, default) or `unit` (hop graph) |
| `--min-window-share` | contacts drawn in gray: present in at least this share of the windows (default 0.5) |
| `--ncols`, `--scale-bar`, `--unit`, `--dpi`, `--format` | panels per row (4), scale bar (50 Å, 0 = none), resolution (300), `png`, `pdf` or `svg` |

The default view depends on the data, so give the same `--up` and `--right` to runs that are compared. The view of
the TCR–CD3 figures (membrane normal vertical with pMHC on top, CD3δε left and CD3γε right) is
`--up 0,0,-1 --right "delta,epsilon_d>gamma,epsilon_g"`.

## Edge usage

A pair (s, t) with σ(s,t) optimal paths sends σ(s,u)·σ(v,t) of them along the step u → v, where u is a tight
predecessor of v in the shortest-path DAG of s and v lies on an optimal s–t path (the tests of
`gcpaths.optimal_paths`, same tie tolerance). `n_paths` of an edge sums these fractions over the pairs with a path and
the windows, so tied paths count 1/σ each and the counts are integers when every optimal path is unique; `share` =
`n_paths` / number of (window, pair) combinations with a path. The fractions of every pair are checked to add up at
both ends.

## Positions

`positions` matches the nodes to the atoms of `--selection` (default `name CA`, one atom per residue) by the `segid`
and `resid` of the node table and averages them over the frames. Every frame is first superposed onto the first frame
used (least-squares fit of the node atoms), keeping that frame's orientation; for a trajectory that is already
aligned, `--no-align` averages it as it is.

## Colors

The residues of TCR, pMHC and CD3 take the part colors of the study figures (blue `#2a78d6`, green `#529f36`, red
`#b0242b`); other labels take slots 1–3 of the dataviz reference palette (`#2a78d6`, `#eb6834`, `#1baf7a`) in sorted
order, and more than three labels need `--colors`. Both sets pass the colorblind checks of the dataviz palette
validator for all pairs on a white surface; the aqua slot sits below 3:1 contrast, so the CSV tables serve as the
table view.

## Python

```python
import sys
sys.path.insert(0, "<repository>/plotting")
import path_maps as pm

panel = pm.make_panel(graphs, sources, targets, positions, labels=nodes["region"], up=[0, 0, -1], title="run 1")
fig = pm.map_figure([panel], kind="paths")                       # or kind="routers", routers=[router_table]
fig.savefig("path_usage.png", dpi=300)
pm.draw_router_map(ax, panel, router_table, label_top=3)           # on your own matplotlib Axes
positions = pm.mean_positions("top.pdb", "traj.xtc", nodes, step=10)
```

## Tests

```bash
python -m pytest plotting/tests
```

Edge usage is checked against NetworkX path enumeration and, for tied weighted paths, brute-force enumeration;
mean positions against an in-memory trajectory of rigid motions; the drawn line widths, circle sizes, label spacing
and the three commands directly. Tests that need MDAnalysis are skipped without it.
