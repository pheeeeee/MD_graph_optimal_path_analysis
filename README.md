# gcpaths

Optimal paths, betweenness, shuffle tests, knockouts and domain-level routes on residue networks whose edges carry
generalized correlations (GC) of motions, for example from molecular dynamics with
[dynetan](https://github.com/melomcr/dynetan). The question it answers: how is a set of *source* residues (e.g. a
binding site) coupled to a set of *target* residues through the network, which residues carry that coupling, and is
their role set by the correlation pattern or only by the contacts?

Each analysis is one independent function. Inputs are per-window graphs and source and target nodes; outputs are
pandas tables.

| Function | Question | Definition |
|---|---|---|
| `optimal_paths` | shortest path of every source–target pair (edge length −ln GC, or 1 for contacts only) | [Methods 1–2](docs/methods.md#1-optimal-paths--optimal_paths) |
| `source_target_betweenness` | which nodes carry the optimal paths | [Methods 3](docs/methods.md#3-sourcetarget-betweenness--source_target_betweenness) |
| `shuffle_test` | does a node carry paths because of the correlation pattern (plain or stratified edge shuffles)? | [Methods 4](docs/methods.md#4-shuffle-tests--shuffle_test) |
| `router_knockout` | is a node a bottleneck or one of several equivalent routes? | [Methods 5](docs/methods.md#5-router-knockout--router_knockout) |
| `domain_routes` | which domains do the paths cross, and where do they enter a region? | [Methods 6](docs/methods.md#6-domain-level-routes--domain_routes) |

Equally short paths are counted exactly, so results do not depend on how ties are broken.

Besides the package, the repository holds an **agent skill** that takes a whole study from residue graphs to a
verified report, for any system and for other edge weights than a correlation
([below](#agent-skill-from-graphs-to-a-verified-report)). [CONTRIBUTING.md](CONTRIBUTING.md) says how the
repository is organized, and how to change the package or the skill and test the change.

[demo.ipynb](demo.ipynb) runs every analysis on a small toy network and checks each result against an independent
computation (NetworkX enumeration of paths, recomputation from the definitions).
[tutorial/walkthrough.ipynb](tutorial/README.md) runs the whole workflow, router ranking and path maps included, on a
synthetic network with a planted route of correlations, in Python and as command-line steps.

## Installation

```bash
pip install .            # from a clone of this repository
pip install ".[test]"    # also pytest and networkx, to run the tests
```

Requires Python ≥ 3.9 with NumPy, SciPy, pandas and pyarrow.

## Quick start

```python
import pandas as pd
import gcpaths as gp

edges = pd.read_parquet("edges.parquet")        # columns: window, node_i, node_j, gc
nodes = pd.read_csv("nodes.csv")                # columns: node, domain, module (one row per node)
graphs = gp.graphs_from_edges(edges, n_nodes=len(nodes))
sources = [12, 13, 40]                          # e.g. residues contacting a ligand
targets = [1400, 1401, 1430, 1431]              # e.g. residues of a distant site
groups = ["chainC", "chainC", "chainD", "chainD"]
domains = nodes["domain"].tolist()              # domain label of every node
modules = nodes["module"].fillna("").tolist()   # entry-region module of every node ("" outside the region)

paths = gp.optimal_paths(graphs, sources, targets)                  # GC-weighted graph
hops = gp.optimal_paths(graphs, sources, targets, length="unit")    # contact topology only
betweenness = gp.source_target_betweenness(graphs, sources, targets, paths=paths)
test = gp.shuffle_test(graphs, sources, targets, n_shuffles=1000, key="run-1")
knockout = gp.router_knockout(graphs, sources, targets, target_groups=groups)
routes = gp.domain_routes(graphs, sources, targets, domain_of=domains, module_of=modules, paths=paths)
```

`paths.pairs` has one row per window and pair (distance, number of steps, number of optimal paths, a representative
path); `paths.fractions` gives the fraction of optimal paths through every node. `test.residues` holds the observed
betweenness, the shuffle mean, SD, z and p-values per node; `test.pairs` compares path lengths. See the docstrings
for every column.

## Command line

```bash
gcpaths paths       --edges edges.parquet --nodes nodes.csv --endpoints endpoints.csv --out results/paths
gcpaths betweenness --edges edges.parquet --nodes nodes.csv --endpoints endpoints.csv --out results/betweenness
gcpaths shuffle     --edges edges.parquet --nodes nodes.csv --endpoints endpoints.csv --out results/shuffle \
                    --n-shuffles 1000 --key run-1 [--stratify]
gcpaths knockout    --edges edges.parquet --nodes nodes.csv --endpoints endpoints.csv --out results/knockout
gcpaths routes      --edges edges.parquet --nodes nodes.csv --endpoints endpoints.csv --out results/routes
```

Every command writes parquet tables and a `manifest.json` (parameters, configuration hash, SHA-256 of inputs and
outputs, versions) and refuses to overwrite earlier outputs unless given `--overwrite`.

### Input tables (`.parquet`, `.csv` or `.tsv`)

| Table | Columns |
|---|---|
| edges | `window`, `node_i`, `node_j` (`node_i < node_j`), `gc` (`0 < gc < 1`); one row per edge and window |
| nodes | `node` (`0 .. N-1`); `part` for `shuffle --stratify`; `domain` and optionally `module` for `routes` |
| endpoints | `node`, `role` (`source` or `target`), optionally `group` (a label for every target, or for none) |

The endpoints table names the residues where the paths start (`source`) and end (`target`), by the node numbers of
the other two tables. A residue appears at most once, and the row order sets the order in the outputs. `group` labels
the targets (for example by subunit) for `knockout` and `routes`, which then report each group and `all`; give every
target a group or none, and leave the sources' group empty. Other columns are ignored. Example:

```csv
node,role,group,name
2,source,,Vα1
3,source,,Vβ1
13,target,γ,γ2
15,target,δ,δ2
17,target,ζ,ζ2
```

Node numbers belong to one set of graphs, so runs whose residues are numbered differently each need their own
endpoints file. [demo.ipynb](demo.ipynb), Section 9, writes all three files for a toy network and runs the command
line on them.

## Router ranking

[router_ranking/](router_ranking/README.md) ranks the routers of a run, residues that are neither sources nor targets,
by their source–target betweenness and writes every rank with its node id and residue id (`top_routers.csv`, top 20
by default; ties share a rank):

```bash
python router_ranking/rank_routers.py --edges edges.parquet --nodes nodes.csv --endpoints endpoints.csv \
    --out results/routers --top 20
```

## Path maps

[plotting/](plotting/README.md) draws the optimal paths (line width = share of the paths along each edge, tied paths
counted exactly) and the routers on a 2D view of the residue graph, one panel per run on a common scale; residue
positions come from a table (`node, x, y, z`), e.g. the mean Cα positions of a trajectory. Needs matplotlib
(`pip install ".[plot]"`), and MDAnalysis for the positions.

```bash
python plotting/path_maps.py positions --topology top.pdb --trajectory traj.xtc --nodes nodes.csv --out maps
python plotting/path_maps.py paths   --edges edges.parquet --nodes nodes.csv --endpoints endpoints.csv \
    --positions maps/positions.csv --out maps
python plotting/path_maps.py routers --edges edges.parquet --nodes nodes.csv --endpoints endpoints.csv \
    --positions maps/positions.csv --routers results/routers/top_routers.csv --out maps
```

## Agent skill: from graphs to a verified report

[.claude/skills/gcpaths-report/](.claude/skills/gcpaths-report/SKILL.md) is a skill for coding agents: Claude Code
loads it from that folder, and any other agent can read it as documentation ([AGENTS.md](AGENTS.md) points to it). It
takes a complete study with this package through ten stages, for any system: input tables from weighted graphs (a
correlation, a stiffness or any other positive weight), the ten commands of a run, checks of the outputs, summary
tables per window, run and condition, figures, and a report in which every number is computed a second time from
the primary outputs. It records the decisions that were settled when the workflow was first carried out, so that an
agent without any context can do the work without asking for them.

Its scripts need no editing for a new system. They read the three input tables and one small file, `study.json`,
which names the runs and their conditions:

```bash
S=.claude/skills/gcpaths-report/scripts
python $S/make_node_tables.py --residues residues.csv --sources "A:1-3" --targets "S:7-8" --out data/gcpaths_inputs
python $S/make_gc_edges.py --edges raw.csv --kind stiffness --column k_pN_nm --out data/gcpaths_inputs/run1/edges.parquet
python $S/describe_graphs.py                                       # the graphs in numbers, before any run
python $S/second_classes.py --part chain                           # a second set of classes for the stratified shuffle
bash   $S/run_all.sh run1 data/gcpaths_inputs results/gcpaths      # the ten commands of one run
python $S/check_outputs.py                                         # input tables, manifests, consistency
python $S/summarize.py && python $S/check_summary.py               # summary tables, and the paths again with NetworkX
python $S/report.py                                                # tables, figures and numbers of the report
python $S/check_report.py                                          # every table cell again from the package outputs
python $S/test_the_check.py                                        # values changed on purpose have to be caught
```

The folder also holds an environment file and a driver with one command per stage, LaTeX skeletons of the report
sections, and test cases for the skill itself.

## Reproducibility

- Deterministic: the representative path of pair (s, t) in window w is drawn with
  `random.Random(f"{seed}:{length}:{w}:{s}:{t}")`; shuffle m of window w uses
  `numpy.random.Generator(PCG64(SeedSequence([seed, crc32(key), w, m])))`. Shuffles are reproducible for a given
  NumPy version.
- Path counts are exact integers. Two lengths in a window graph count as equal if they differ by at most
  `tol * max(1, D)`, D being the largest source–target distance of that graph (default `tol = 1e-9`, at most `1e-6`:
  the tolerance only absorbs rounding). One value per graph means a near-tie is decided the same way everywhere;
  inputs for which equally short paths are ill-defined stop with an error.
- The order of edges within a window never changes distances, counts or fractions, only which tied path is drawn as
  the representative path.
- Cheap consistency checks run inside every analysis (path counts from both ends agree, every representative path
  is optimal, shuffles are permutations, removing a node never shortens a path); `gcpaths.checks` recomputes
  quantities independently with NetworkX.

## Tests

```bash
python -m pytest
```

The tests compare against NetworkX (distances, all shortest paths, subset betweenness), brute-force enumeration of
paths (ties, knockouts, entry modules) and direct recomputation (shuffles), and check the command-line interface.

The scripts of the agent skill have a self-test of their own, a small study on synthetic data with known answers
(about two minutes; see [CONTRIBUTING.md](CONTRIBUTING.md)):

```bash
bash .claude/skills/gcpaths-report/tests/selftest.sh
```

## Citation and license

See [CITATION.cff](CITATION.cff). BSD 3-Clause License ([LICENSE](LICENSE)).
