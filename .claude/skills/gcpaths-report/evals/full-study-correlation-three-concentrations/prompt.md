---
tags: [skill-creator]
max_turns: 400
timeout_seconds: 10800
allowed_tools: [Read, Glob, Grep, Skill, Write, Edit, Bash]
---

`graphs/edges_all_runs.parquet` has the residue graphs of six simulations of one complex at three ligand concentrations: `c0_a` and `c0_b` without ligand, `c2_a` and `c2_b` at 2 mM, `c10_a` and `c10_b` at 10 mM. One row per contact and frame block: `simulation`, `frame_block`, `res_a`, `res_b`, `gcorr` (the generalized correlation of the two residues in that block). `res_a` and `res_b` are row numbers of `graphs/residues.csv`, counted from 0. A block is 10 ns of trajectory; the first one starts at 20 ns.

Does the coupling between the peptide (chain C, residues 3 to 6) and the tails of subunits W and X (residues 6 to 8) change with the ligand concentration? Run the path analysis and write the report.

Input files: graphs/edges_all_runs.parquet, graphs/residues.csv
