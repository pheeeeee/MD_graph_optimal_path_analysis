# Changelog

## Unreleased

- `router_ranking/rank_routers.py` (outside the package): routers ranked by source-target betweenness, written with
  their node and residue ids (`top_routers.csv`, top 20 by default; competition ranking, ties share a rank), with a
  run manifest.
- `plotting/path_maps.py` (outside the package; matplotlib, MDAnalysis for positions): path usage maps (edge width =
  share of the optimal paths along the edge, tied paths counted exactly; `edge_usage.csv`) and router maps (circle
  area grows with B, residue-id labels kept apart), one panel per run on a common scale, from a positions table
  (mean Cα positions of a trajectory: `positions` command) and a chosen view; run manifests.
- `tutorial/walkthrough.ipynb`: the whole workflow on a synthetic pMHC–TCR–CD3-like network with a planted route of
  correlations (two runs, with and without it): every analysis, router ranking and path maps in Python, then the same
  as command-line steps with saved files and manifests; outputs in `tutorial/outputs/`.
- `.claude/skills/gcpaths-report/` (outside the package): an agent skill for a complete study with the package, from
  weighted graphs to a verified report, for any system. Stage-by-stage instructions with the decisions already made;
  references for the input tables, the runs, the summary tables, the figures, the report, its verification and the
  cases that differ with the data; scripts that read the input tables and one study file (`make_node_tables.py`,
  `make_gc_edges.py`, `describe_graphs.py`, `second_classes.py`, `run_all.sh`, `check_outputs.py`,
  `reachability.py`, `summarize.py`, `check_summary.py`, `report.py`, `check_report.py`, `test_the_check.py`,
  `audit_numbers.py`); an environment file and a driver with one command per stage; LaTeX skeletons of the report
  sections, for stiffness and for correlation weights; test cases; a self-test of the scripts
  (`tests/selftest.sh`). `AGENTS.md` points agents to it, and `CONTRIBUTING.md` says how to change the package or
  the skill and how to test the change.

## 0.1.0 (2026-12-01)

First release.

- `optimal_paths`: shortest path of every source-target pair per window, on edge length -ln(gc) or 1; exact counts of
  equally short paths, the fraction of them through every node, and one seeded representative path per pair.
- `source_target_betweenness`: fraction of the optimal source-target paths through every node, per window and
  averaged over windows.
- `shuffle_test`: observed betweenness and path lengths against plain or stratified (class-preserving) edge-length
  shuffles; mean, SD, z and one-sided permutation p-values.
- `router_knockout`: extra length of the best detour when a node is removed, and pairs that lose every path.
- `domain_routes`: domain-level routes, domain occupancy and the module through which paths enter a region.
- Command-line interface `gcpaths {paths,betweenness,shuffle,knockout,routes}` with run manifests.
- `demo.ipynb`: every analysis on a toy network, each checked against an independent computation.
