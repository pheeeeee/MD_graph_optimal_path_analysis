---
tags: [skill-creator]
max_turns: 400
timeout_seconds: 10800
allowed_tools: [Read, Glob, Grep, Skill, Write, Edit, Bash]
---

The folder `graphs/` has residue graphs of two simulations of one receptor complex, `control` and `channel`: six time windows each, and every edge carries the generalized correlation of its two residues. `graphs/nodes.csv` describes the residues, `graphs/endpoints.csv` names the sources and the targets, and `graphs/positions.csv` gives a position for every residue.

Run the optimal-path analysis for both runs and write the report.

Input files: graphs/nodes.csv, graphs/endpoints.csv, graphs/positions.csv, graphs/control/edges.parquet, graphs/channel/edges.parquet
