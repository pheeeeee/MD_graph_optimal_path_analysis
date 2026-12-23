---
tags: [skill-creator]
max_turns: 40
timeout_seconds: 1200
allowed_tools: [Read, Glob, Grep, Skill, Write, Edit, Bash]
---

`raw_edges.csv` has the edges of one simulation run in two time windows. The weight of an edge is the stiffness of its residue pair in pN/nm: k = kBT / variance of the Cα–Cα distance, at 300 K. I want optimal paths on these graphs with gcpaths. Make the edge table for the package and tell me what the length of an edge and of a path then means.

Input files: raw_edges.csv
