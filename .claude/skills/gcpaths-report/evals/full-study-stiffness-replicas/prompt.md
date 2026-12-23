---
tags: [skill-creator]
max_turns: 400
timeout_seconds: 10800
allowed_tools: [Read, Glob, Grep, Skill, Write, Edit, Bash]
---

`graphs/` has residue graphs of five simulations of one protein complex: three without the ligand (`apo_r1` to `apo_r3`) and two with it (`ligand_r1`, `ligand_r2`). Each run has an `edges.csv` with one row per contact and time window; the weight is the stiffness of the residue pair in pN/nm (k = kBT / variance of the Cα–Cα distance, 300 K). `graphs/residues.csv` lists the residues, `graphs/windows.csv` the times of the windows, `graphs/positions.csv` a position for every residue.

I want to know how the binding loops (residues 1 to 3 of chains A and B) are coupled to the far ends of the four small subunits (residues 7 and 8 of chains S, T, U and V). Run the path analysis and write the report.

Input files: graphs/residues.csv, graphs/windows.csv, graphs/positions.csv, graphs/apo_r1/edges.csv, graphs/apo_r2/edges.csv, graphs/apo_r3/edges.csv, graphs/ligand_r1/edges.csv, graphs/ligand_r2/edges.csv
