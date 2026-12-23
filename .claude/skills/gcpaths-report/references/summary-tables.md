# Stage 6: summary tables

The package writes one table per command, window and pair. A report needs values per run and per condition, and it
needs them defined. `scripts/summarize.py` builds them for any system, and `scripts/check_summary.py` computes them a
second time from the edge tables:

```bash
python scripts/summarize.py        # reads study.json; writes <summary>/*.csv, checks.csv, manifest.json
python scripts/check_summary.py    # paths again with NetworkX; writes <summary>/check_summary.csv
```

Both read `study.json` (`templates/README.md` lists its keys). This page says what the tables contain, so that you
can define every quantity in the plan and in the report, and so that you know what a number means before you quote
it.

## Contents

1. Principles
2. Notation
3. Averaging
4. Quantities
5. Tables
6. Checks
7. Practical notes

## 1. Principles

- **Define first.** Write every quantity you will report as a formula into the plan. A share "of the paths" means
  nothing until you say of which pairs, in which window, and whether the two ends of a path count. The formulas
  below are the ones the script implements; copy them.
- **The package's numbers are used as they are.** The summary script only counts and averages; it computes no path.
  This keeps one source of truth and makes the independent check meaningful.
- **Every value at three levels**: window, run, condition, and for all targets as well as for each target group.
- **The pieces are kept.** Run values stand beside condition values, window values beside run values. The report
  needs the spread, and the checks need the parts.

## 2. Notation

One window w of one run; its edges E_w; ℓ_e(w) the length of edge e (for stiffness weights the variance of the pair
distance). Sources S, targets T, target groups T_g. P_w: the pairs (s, t) that have a path in window w; P_w^g those
with t in T_g. For a pair with a single optimal path p = (v_0 = s, v_1, …, v_n = t): int(p) = {v_1, …, v_{n−1}} are
the residues between its ends and E(p) its edges. *End residues* are the sources and targets together.

**Unique paths.** The counts below follow the one optimal path of every pair. With real-valued weights a pair has
one; the script checks it (`n_shortest_paths` = 1 for every pair with a path) and stops otherwise, because counts
along one representative path would then be wrong. With the hop length a pair usually has many shortest paths; there
the package's fractions over all of them are used, never a single path.

## 3. Averaging

- A **share** X is counted in each window. Run value: the mean of its window values. Condition value: the mean of
  the run values of the condition. This is the package's own rule for a run.
- For a condition with several runs, the smallest and the largest run value stand beside the mean (`_run_min`,
  `_run_max`). A condition with one run has no spread; none is invented from its windows.
- A **quantity of single pairs** (path length, number of steps): quantiles over the pairs of a window. A run row
  pools the pairs of its windows, a condition row those of all its windows. The smallest and largest of the window
  medians are stored too: they show a single odd window that a pooled median hides.
- A **target group without any pair with a path in a window**: that window is left out of the run value of the
  group (the package's rule for its own group tables). `numbers.csv` counts these cases. A window in which *no* pair
  has a path stops the script: such a run cannot be summarized (`running.md`, section 6).
- The mean number of extra steps (`h_mean`) is averaged like a share: per window, then over the windows of a run,
  then over the runs. In a condition row, `share_with_path` is the mean of the run shares, so it can differ slightly
  from `pairs_with_path / pairs` of the same row when the runs have different numbers of windows.
- Shares are stored as fractions between 0 and 1; `report.py` turns them into percent.

## 4. Quantities

**Per pair** (weighted length):

    d = Σ_{e ∈ E(p)} ℓ_e           length of the optimal path
    K = k_B T / d                   nominal stiffness of the path, if ℓ is a variance (springs in a row)
    n                               number of steps
    n_min                           hop distance: the fewest steps of any path of the pair
    h = n − n_min ≥ 0               extra steps
    m = max_{e ∈ E(p)} ℓ_e          the weakest step
    c = m / d,  1/n ≤ c ≤ 1         part of the path length that the weakest step carries

If the weight is a correlation r and ℓ = −ln r, there is no K: exp(−d) is the product of the correlations along the
path, and the weakest step is the edge with the smallest r (the package's `min_gc`). If several steps of a path are
equally long (within a relative 10⁻¹²), the first of them along the path is the weakest step, and `soft_ties` counts
such paths.

`paths.csv` gives per window, run and condition, for all targets and per group: pairs with a path (number and
share); quantiles of d (5, 25, 50, 75, 95 %, smallest, largest) and K at the same quantiles; median and largest n;
median n_min; share of pairs with h = 0 and the mean h; median c and the share of pairs with c ≥ 0.5; the share of
pairs whose weakest step falls in each class of edges.

**Classes of edges.** Every residue has a class: the column `class` of the label table or of `nodes.csv`, else
`part`, else `domain`. An edge is "inside X" when both residues have class X and "X–Y" otherwise. Choose the classes so that they
follow the way a path must travel: the part that holds the sources, each interface a path has to cross, the part
that holds the targets. `class_order` in `study.json` fixes the order of X and Y; `edge_classes` renames or merges
classes (`{"interface": ["A–C", "B–C"]}`).

**Router share** (the package's source–target betweenness):

    B_w(v) = |{(s,t) ∈ P_w(v) : v ∈ int(p_w(s,t))}| / |P_w(v)|,     P_w(v) = pairs of P_w without v at an end
    b_w(v; g)                       the same share among the pairs of P_w^g

- For a residue that is not an end residue, B_w(v) is the share of all optimal paths of the window through it.
- **Rank**: among the residues that are not end residues and have a positive value, rank = 1 + the number of
  residues with a larger value. Values within 10⁻¹² are equal and share a rank.
- **Router set** of a run or condition: the residues of rank 20 or better (`top`). It can hold more than 20.
- End residues also lie on paths of other pairs. They are not ranked; `end_residues.csv` lists them, with the
  denominator P_w(v).
- The same with the hop length: B^hop, its ranks, its router set.

**Region share.** For a set of residues R (a domain, or a named region of the label table):

    g_w(R) = |{(s,t) ∈ P_w : int(p_w(s,t)) ∩ R ≠ ∅}| / |P_w|

A path through several residues of R counts once, so g is not the sum of the router shares of its residues. The
two ends of a path do not count.

**Edge share.**

    f_w(e) = |{(s,t) ∈ P_w : e ∈ E(p_w(s,t))}| / |P_w|          0 if e is not an edge of the window
    q_w(e) = share of the pairs whose weakest step is e

The sum of f over the edges of a class is the mean number of steps of that class on a path. `edges_summary.csv`
gives per run and condition the number of edges used, the number with f ≥ 0.01, and the part of Σ f that the 20
busiest edges carry. `edges.csv` keeps with every edge its class, the two domains, its length in each window and the
number of windows in which it exists.

**Entry and exit** (only with a target region: residues with a `module`). A path starts outside the target region
and ends inside it. Let j be the first step that ends inside. The edge {v_{j−1}, v_j} is the *first crossing*; the
module of v_j is the entry module; the domain of v_{j−1} is the exit domain. `entry_exit.csv` gives the share of the
pairs per entry module, per group of modules (`module_groups`), per exit domain and per exit chain; the share that
enters through the module of its own target, and through the module group of its own target (a module that belongs
to no group stands for itself); and the share of paths with more than one edge between the target region and the
rest. Rows for the exit chain are written when the domains outside the target region group into fewer chains. `crossings.csv` gives the share of every first
crossing. Routes and occupancy come from the package's `routes` tables.

**Differences between conditions** (only with a `reference_condition` of two or more runs). Every other condition is
compared with the runs of the reference, not with their mean alone:

    b_0(v)   = mean of the reference runs
    b_c(v)   = mean of the runs of condition c
    Δ_c(v)   = b_c(v) − b_0(v)
    change at c:      |Δ_c(v)| ≥ 0.10  and  every run of c above the largest, or below the smallest, reference run
    consistent at c:  in addition, every window value of c lies beyond every reference window value

`condition_changes.csv` holds the flags for every residue on a path, for both lengths. If the conditions are ordered
(`condition_values`), a Spearman correlation of the condition values with the order is added. It is a description,
not a test: with five values it can take few values. A change that appears with the hop length as well is already
in the contacts.

**Weighted against contacts only.** Per run and condition, over the residues that are not end residues: the sizes of
the two router sets and of their intersection; the Spearman correlation of B and B^hop over the residues with a
positive value in either; and three measures of concentration, for both lengths:

    T_1 = largest B,    T_20 = sum of the 20 largest B,    N_eff = (Σ_v p_v²)^(−1) with p_v = B(v) / Σ_u B(u)

**Shuffle tests.** Per residue and run, from the package: observed B, mean and SD of the shuffled B, z, p_high and
p_low; per router set the number of residues with p_high ≤ 0.05. Per window, run and condition for the pairs: the
share with p_longer ≤ 0.05, the share with p_shorter ≤ 0.05, and the median of d / (median shuffled d). Both for the
plain and the stratified shuffle. The p-values are per residue or per pair and not corrected; say so wherever they
appear.

**Knockout.** Per removed residue, run and group, from the package: the mean added length over the pairs that keep
a path, the share of pairs that lose every path, the largest added length of a single pair. Identity that the
script checks: with unique paths, (pairs lengthened + pairs lost) / pairs = b_w(x; g).

**Another weight on the same contacts** (optional, `other_routers`). Router shares of the same residues, windows,
sources and targets with another weight: the router sets in common and the rank correlations. Verify first that the
two graph sets have the same edges.

## 5. Tables

One CSV per kind of row, each with `level` (window, run, condition) and `group` (all, or a target group):

| file | one row per | content |
|---|---|---|
| `paths.csv` | level, run or condition, window, group | the per-pair quantities above |
| `pairs.csv` | pair with a path, window | d, n, n_min, h, m, c, class of the weakest step, route: what `paths.csv` is counted from |
| `routers_runs.csv` | residue, run | B of the run and of its windows, rank, router-set flag, the hop columns, shuffle columns, knockout columns, labels |
| `routers_conditions.csv` | residue, condition | B with smallest and largest run, rank, router-set flag, number of runs in whose set it is, hop columns, shuffle columns |
| `routers_top.csv` | residue in the router set of some condition | B and rank in every condition |
| `routers_groups.csv` | residue, run or condition, group | b(v; g) |
| `end_residues.csv` | end residue, run or condition | B with its own denominator |
| `regions.csv` | region, run or condition, group | g, number of residues |
| `edges.csv`, `edges_summary.csv` | edge, …; run or condition | f, q, class, lengths per window; counts and concentration |
| `entry_exit.csv`, `crossings.csv` | kind of entry or exit, …; first crossing, … | entry, exit and crossing shares |
| `routes.csv`, `occupancy.csv` | route or domain, … | from the package |
| `condition_changes.csv` | residue, length | the rule above, flags per condition |
| `hop_comparison.csv`, `other_comparison.csv` | run or condition | sets in common, correlation, concentration |
| `shuffle_pairs.csv`, `knockout.csv` | … | as above |
| `numbers.csv` | a value a text is likely to quote | name, value, unit, table |
| `checks.csv`, `manifest.json` | check; – | result of every check; the study file, the hashes of everything read and written |

Residue rows carry the node number, a short id, residue name and number, chain, domain, named region and role. A
residue is printed as "domain Res12", with its named region in brackets where it has one. `adapting.md`, section 7,
lists which tables are left out when the study has no target groups, no target region, no reference or no other
weight.

## 6. Checks

Inside `summarize.py` (it stops at the first failure and writes `checks.csv`):

- **V1** the runs of `study.json` are read, each with its ten manifests; the tables name the same residues, sources
  and targets; some pair has a path in every window;
- **V2** one optimal path for every pair with a path (weighted length);
- **V3** every step of a stored path is an edge of its window; the summed length equals the package's `length`, the
  largest edge length equals −ln(`min_gc`);
- **V4** B counted from the stored paths equals `betweenness.parquet`; the run value is the mean of the windows;
- **V5** the ranks equal `top_routers.csv`, for both lengths;
- **V6** entry shares, occupancy and routes counted from the stored paths equal the package's `routes` tables;
- **V7** identities: Σ_e f = mean steps; a region share lies between the largest share of its residues and their
  sum; entry shares, exit shares and classes of the weakest step each sum to 1; every share lies in [0, 1];
  lengthened + lost = b; a pair has a hop path exactly when it has a weighted path, and h ≥ 0;
- **V8** region and edge shares counted a second way (from `path_fractions.parquet`) equal those from the `path`
  column;
- **V11** every run value is the mean of its windows, every condition value the mean of its runs; the flags of the
  change rule computed a second time by a plain loop.

In `check_summary.py`, which shares no function with the first script (**V9**): the optimal paths computed again
with NetworkX from the edge tables (Dijkstra on the lengths, breadth-first search for the hop distance), and from
them the tables of paths, router shares, region shares, edge shares, entry, exit and crossings. Agreement: 10⁻⁹.

Both must end without a failed check before you write a sentence. Put the number of checks and the largest
difference into the report ("Data and programs").

## 7. Practical notes

- A quantity computed from the *mean* shares of several runs (a rank correlation, N_eff, the overlap of router sets)
  can lie outside the range of the same quantity in the single runs, because averaging spreads the shares over the
  residues of all runs. That is not an error. Both are in the tables; say so where the numbers are shown.
- Shares that are equal as fractions can differ in the last bit as floating-point means. Ranks treat values within
  10⁻¹² as equal, and rank correlations are taken on shares rounded to 12 decimals, so that such a difference never
  decides an order. Do the same in any ranking of your own.
- A source or target that is an end of every pair (a single source, a single target) has no router share: the
  package gives none, and the residue is left out of `end_residues.csv`.
- Residues that share a rank lie on the paths of the same pairs only if you check it on the path lists; equal
  values alone do not show it.
- `numbers.csv` holds values that a text often quotes. When the text needs a number that no file holds, compute it
  in a few lines of your own from the summary tables, write it to a file, and put it into the check of the report
  like any other.
- If you need a table the script does not write, add a script of your own that reads the summary tables; do not
  edit the scripts of the skill inside the clone.
