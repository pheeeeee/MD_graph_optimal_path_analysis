# Router ranking

`rank_routers.py` ranks the routers of a run, the residues (neither sources nor targets) that carry optimal
source–target paths, by their source–target betweenness B, and writes every rank with its node id and residue id. It
uses the `gcpaths` package of this repository (`../src`, found automatically) and does not change it.

## Command line

```bash
python router_ranking/rank_routers.py --edges edges.parquet --nodes nodes.csv --endpoints endpoints.csv \
    --out results/routers [--top 20] [--length neg_ln_gc|unit] [--residue-columns segid,resid,resname]
```

| Option | Meaning |
|---|---|
| `--out` | output directory (where to save) |
| `--top` | number of ranks kept (default 20) |
| `--length` | `neg_ln_gc`: GC-weighted graph, edge length −ln gc (default); `unit`: hop graph |
| `--residue-columns` | columns of `--nodes` that identify the residue (default `segid,resid,resname`) |

The input tables are those of the `gcpaths` commands ([README](../README.md#input-tables-parquet-csv-or-tsv)); the
node table also needs the residue columns. The command writes `<out>/top_routers.csv` and `<out>/manifest.json`
(parameters, configuration hash, SHA-256 of this script, of the inputs and of the output, versions) and refuses to
overwrite them unless given `--overwrite`.

## Output: `top_routers.csv`

| Column | Meaning |
|---|---|
| `rank` | competition rank, 1 = largest B |
| `node` | node id of the graph, as in the input tables |
| `segid`, `resid`, `resname` | residue id, copied from the node table (`--residue-columns`) |
| `betweenness` | B of the run: mean over windows of the fraction of optimal source–target paths through the residue ([Methods 3](../docs/methods.md#3-sourcetarget-betweenness--source_target_betweenness)) |
| `n_windows_on_path` | windows in which the residue lies on at least one optimal path |
| `n_windows` | windows of the run |

Rows are sorted by rank, then node.

## Ranking rule

- Ranked residues: neither a source nor a target, and B > 0 (B = 0: on no optimal path; B is undefined when the
  residue has no source–target pair with a path in some window).
- Competition ranking: rank = 1 + the number of ranked residues with a larger B (values within `eps` = 1e-12 count as
  equal), so equal values share a rank and the next rank skips (1, 2, 2, 4).
- Every residue with rank ≤ `top` is kept: ties at the cutoff give more than `top` rows, and a run with fewer
  routers gives fewer.

## Python

```python
import sys
sys.path.insert(0, "<repository>/router_ranking")
import rank_routers as rr

routers = rr.top_routers(graphs, sources, targets, nodes, top=20)        # from the window graphs
routers = rr.rank_routers(betweenness, nodes, sources, targets, top=20)  # from a source_target_betweenness table
```

## Edge weights other than GC

Paths use the edge length −ln(gc) (or 1 with `--length unit`). For another weight, choose an edge length ℓ > 0 and
pass gc = exp(−ℓ), so that −ln(gc) = ℓ (for example ℓ = 1/κ for a spring constant κ). Edges of weight 0 have no
finite length and must be left out.

## Tests

```bash
python -m pytest router_ranking/tests
```

B is recomputed with NetworkX and the ranks by brute force from the definition; small hand-made graphs check ties at
the cutoff, the excluded residues, the window counts and the command line.
