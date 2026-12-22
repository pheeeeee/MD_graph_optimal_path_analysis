# Stage 3: the input tables

The package reads three tables per run. Build them once, check them, and record what they were built from. Every
later result depends on them, and a wrong label here is invisible until the report.

## Contents

1. The three tables
2. From a weight to `gc`, and what a path length then means
3. Labels: `part`, `domain`, `module`, and the label table
4. Sources, targets and groups
5. Runs, conditions and `study.json`
6. Manifest
7. Checks before any run

## 1. The three tables

Default folder: `data/gcpaths_inputs/` in the study (below `<inputs>`). The package README gives the required
columns. Write more than the minimum, because the tables of the report need names for residues.

**`<inputs>/<run>/edges.parquet`**: one row per edge and window, sorted by `window`, `node_i`, `node_j`.

| column | content |
|---|---|
| `window` | index of the time window, 0 to K−1, a whole number |
| `node_i`, `node_j` | node numbers, whole numbers, `node_i < node_j`; a pair occurs once per window |
| `gc` | the value the package turns into a length, strictly between 0 and 1 (section 2) |
| the length, for example `edge_length` | keep it beside `gc`; the package ignores extra columns. Name the column in `study.json` (`"length": {"column": ...}`) |

**`<inputs>/nodes.csv`**: one row per residue of the system, also for residues that have no edge in any window.

| column | content |
|---|---|
| `node` | 0 to N−1, the numbering of the edge tables |
| `segid`, `resid`, `resname` | chain letter, residue number, residue type: the tables print "domain Res12" from them |
| `chain`, `node_id` | the chain name used in the report; a short unique name (optional; default: `segid`, `segid:resid`) |
| `part` | class label for the stratified shuffle (section 3) |
| `domain` | domain label for the routes and the region shares (section 3) |
| `module` | entry module inside the target region, empty elsewhere (section 3) |

**`<inputs>/endpoints.csv`**: `node`, `role` (`source` or `target`), `group` (for targets), `name`. Sources first, each
role in node order; the row order sets the order of the outputs.

The scripts of this skill read one `nodes.csv` and one `endpoints.csv` for all runs of a study. Runs whose residues
differ are separate studies (`adapting.md`, section 6).

Name a run by what distinguishes it (`apo_r1`, `ligand_r2`). The name is the folder of its outputs and the key of
its shuffle tests; changing it later means running the shuffles again.

## 2. From a weight to `gc`, and what a path length then means

The package has two edge lengths and no others: `neg_ln_gc`, which is −ln(gc), and `unit`, which is 1 for every edge.
So the question is always: *which length do I want, and which `gc` gives it?*

| The edge carries | Length to use | `gc` to write |
|---|---|---|
| a generalized correlation r, 0 < r < 1 | −ln r | r itself |
| the variance s² of the distance of the pair (Å²) | s² | exp(−s²) |
| a stiffness k = k_B T / s² (for example pN/nm) | s² = k_B T / k | exp(−k_B T / k) |
| any other "larger is weaker" length ℓ > 0 | ℓ | exp(−ℓ) |

With k in pN/nm and s² in Å², k_B T = 1.380649 × T[K]: 414.1947 at 300 K (1 J = 10²¹ pN nm, 1 nm² = 100 Å²). In this
case `gc` is not a correlation; it is only the form in which the package takes a length.

**What the length of a path means** when the length of an edge is a variance:

- The variance s² of a pair is its compliance 1/k times k_B T. A stiff pair is a short edge.
- The length d of a path is the sum of the variances of its contacts, k_B T × Σ 1/k. Compliances of springs in a
  row add, so K = k_B T / d = 1 / Σ(1/k) is the stiffness of the contacts of the path taken as springs in series.
  The optimal path is the chain of contacts between two residues with the highest K.
- K is a nominal value. The summed variance would be the variance of the end-to-end distance only if the contacts
  lay on one line and fluctuated independently. It is not the measured fluctuation between the two end residues,
  and not a stiffness of the molecule. Say so in the report.
- Where the package's documentation speaks of the product of the correlations along a path, read exp(−d).

**How the package's columns read.** The columns are named after GC. With another length, `length` and `gc_length`
are summed lengths in your unit, and −ln(`min_gc`) is the largest edge length on the stored path: its weakest
contact. With `--length unit`, `length` is the number of steps, while `gc_length` and `min_gc` still refer to the
weighted length of that hop path. Write this into the plan; it prevents a wrong caption later.

Rules that keep this honest:

- **Do not rescale the weights** (no division by the maximum, no min–max, no ranks). A common factor changes no
  optimal path, no share of paths and no betweenness, so it is not needed; any other transformation changes the
  result and needs a reason of its own.
- **Choose the unit so that source–target distances are of order 1 or more.** The package treats two path lengths as
  equal when they differ by at most τ · max(1, D), with τ = 10⁻⁹ and D the largest source–target distance of the
  window. With distances far below 1 the floor of 1 makes the tolerance large relative to the lengths, and paths
  that differ can be counted as ties. Variances in Å² usually give distances around 1.
- **Check the range.** Every `gc` must lie strictly inside (0, 1). exp(−ℓ) becomes 0 in double precision for ℓ above
  about 745, and 1 for ℓ below about 10⁻¹⁶. If the largest length is above about 700, divide all lengths of the
  study by one constant, say so in the plan, and remember that distances are then in that unit.
- **Check the round trip.** −ln(gc) must return the length on every edge to a relative 10⁻¹².

`scripts/make_gc_edges.py` does the conversion and these checks for one edge table:

```bash
python scripts/make_gc_edges.py --edges raw.parquet --kind variance  --column var_d_A2 --out <inputs>/run1/edges.parquet
python scripts/make_gc_edges.py --edges raw.csv     --kind stiffness --column k_pN_nm --temperature 300 --out ...
python scripts/make_gc_edges.py --edges raw.parquet --kind correlation --column gc    --out ...
```

It writes `window, node_i, node_j` as whole numbers, `gc`, the length the package gets as `edge_length` (not for a
correlation), and the value column unchanged. It stops, and writes nothing, on a self-loop, a pair given twice, a
value that is not positive, windows that are not numbered 0 to K−1 (`--renumber-windows` renumbers them), or a `gc`
outside (0, 1). `--manifest <inputs>/manifest.json` records the conversion.

When the graphs live in a store with its own layout (several files per run, an index of runs), write a small reader
that produces the same table, and keep the checks.

## 3. Labels: `part`, `domain`, `module`, and the label table

Three columns of `nodes.csv` steer three analyses of the package. Decide them once, for all runs, **before the
first run**: the package records the hash of `nodes.csv` in every manifest, and the output check fails if the file
changes afterwards.

- **`part`** (stratified shuffle): edges whose two nodes have the same part are shuffled among themselves, and so are
  the edges between different parts. Default: the chain. The point of the stratified shuffle is to ask whether a
  result survives when the largest known difference in weight is kept; edges within a chain and edges between
  chains usually differ most. No empty value.
- **`domain`** (routes, region shares): the structural domain of the residue, at the level you want to describe a
  route with ("V domain of the β chain > C domain of the β chain > chain γ"). Chains that are one domain keep their
  chain name. No empty value.
- **`module`** (entry shares): for the residues of the *target region*, the unit through which a path can enter it,
  normally the chain; empty for all other residues. The entry shares of a pair then sum to 1 over the modules. Leave
  the column out when sources and targets lie in the same part (`adapting.md`, section 4).

Labels that only the summary and the report use go into a **label table**, so that they can change without touching
`nodes.csv`: a CSV with one row per residue in the order of `nodes.csv`, named in `study.json` (`"labels"`), with
`node` and any of

- `class`: the class of the residue for the classes of edges (`summary-tables.md`, section 4; default: `part`);
- `region`: the named region of the residue (a loop, a strand), empty where it has none;
- `region_source`: the publication or numbering scheme that defines that name;
- `chain`, `node_id`: if the report should print other names than `nodes.csv` holds.

Name a region only where a source defines it and gives its residues. Never invent a name. If the names come from
unpublished material, do not copy that material or its identifier into anything that leaves the project.

## 4. Sources, targets and groups

- **Reuse before you choose.** If the project has an earlier path study on the same system, use its source and
  target sets unchanged and cite it. Results are comparable only between studies with the same ends.
- Otherwise use the two sets named in the request, by residue ranges, and translate them to node numbers through
  `nodes.csv`.
- Sources and targets must not overlap. Give every target a `group`, normally its chain or subunit, or give none a
  group; sources have an empty group. The package then reports each group and `all`.
- State in the plan how many sources, targets and pairs there are (pairs per window = sources × targets), and how
  many pairs each group has. These numbers reappear in every check.
- If the targets are chain ends and the graphs have no edge between consecutive residues, expect a few targets
  without any edge in some windows (`running.md`, missing paths). That is a property of the graphs, not an error in
  your tables.
- If nothing says what the sources and targets are, and they are not needed for what was asked (for example only
  an edge table was requested), finish what was asked and say in one line what you need to go on: a node table, and
  the two sets as residue ranges.

Example: for a receptor complex, sources are the residues of the loops of the binding site, targets are the last
residues of each chain at the far end, grouped by chain.

## 5. Runs, conditions and `study.json`

Write a small table of the runs into the plan and use the same folder names everywhere:

| folder | run in the graph set | condition | windows | window duration |
|---|---|---|---|---|

- One folder per simulation. Replicas of one condition share the condition name.
- The window duration belongs in this table because weights that are variances grow with the time over which they
  are measured; runs with different window durations are not on one scale (a limit to state in the report). Put
  the times into a window table (`run, window, t_first_ns, t_last_ns, frames`) and name it in `study.json`.
- Note any run that was simulated with other settings than the rest. It stays in its condition, and the report says
  so.

Then write `study.json` in the study folder: the runs with their conditions, the reference condition if one has
replicas, the block `length`, the label table. `templates/study.json` is an example and `templates/README.md` lists
every key. All later scripts read this one file.

## 6. Manifest

Write `<inputs>/manifest.json` with the date, the graph set, and the SHA-256 of every table written and of every file
read (`make_gc_edges.py --manifest` adds one record per edge table). The package records the hashes of its inputs in
the manifest of every command, so a later check can prove that the outputs belong to these tables.

## 7. Checks before any run

Build all tables in memory, check them, and only then write the first one. Then:

```bash
python scripts/check_outputs.py --inputs-only
```

- **E1 edges**, per run: the columns; whole numbers; `node_i < node_j`; nodes inside the node table; no pair twice
  in a window; the windows are 0 to K−1; 0 < `gc` < 1; −ln(`gc`) equals the length column.
- **E2 nodes**: `node` is 0 to N−1; no empty `part` or `domain`.
- **E3 endpoints**: sources and targets only; no residue in both; a group for every target or for none; with a
  target region, every source outside it and every target inside.

It also compares the runs with each other: two runs with the same edge table are an error, and it prints a note
when most contacts of two runs carry the same weight to the last digit, which independent simulations do not do.

What the script cannot check, and you must: that the rows equal the edges of the graph set for that run (compare
counts per window with the store), that the node table lists every residue of the system, and that each end residue
is the residue you meant (compare names, not only numbers).
