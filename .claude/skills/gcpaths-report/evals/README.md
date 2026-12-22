# Test cases of the skill

Each folder is one case in the layout that `claude plugin eval` reads: `prompt.md` (the task as a user would type
it), `case.yaml` (what a good result looks like), `graders/` (one checkable statement per file), `files/` (the
inputs) and `place-files.sh` (copies the inputs into the working folder). They can also be read and run by hand.

| Case | Tests |
|---|---|
| `full-study-two-synthetic-runs` | the whole chain with correlation weights and two single runs, without a question to the user |
| `full-study-stiffness-replicas` | the whole chain with stiffness weights, replicas, a reference condition and unequal windows; a run that is not independent, and shuffle classes that have to be chosen from the weights |
| `stiffness-weights-to-edge-length` | a request that covers one stage: how a stiffness becomes an edge length, and the input checks |
| `checks-user-summary-against-outputs` | text supplied by the user is checked statement by statement before it enters the report; two statements are false on purpose |

The data are synthetic. They are the two runs of the package tutorial (`tutorial/walkthrough.ipynb`): a network of
113 residues in 8 chains with 6 time windows, once with random correlations (`control`) and once with a planted
chain of strongly correlated contacts (`channel`). The output tables of the last case were made with
`scripts/run_all.sh`.

The second case uses the same network under neutral names, with the correlation r turned into a stiffness
414.1947 / (−ln r) and five runs: `apo_r1` and `ligand_r1` are the first four windows of `control` and `channel` as
they are; `apo_r2`, `apo_r3` and `ligand_r2` have every correlation multiplied by a random factor and limited to
0.02 to 0.98. Three properties follow, and a careful study has to find and report each of them:

- `ligand_r1` is `apo_r1` with the planted contacts changed: 1,274 of their 1,302 weights are identical;
- all five runs have the same contacts in every window;
- in the three runs with random factors, 30 to 35 edges carry exactly the largest stiffness, 20,501.94 pN/nm.

The network has three structural units (chains L and R; A and B; S, T, U and V), and the edges between units are
about three times as long as those inside a unit. The residue table gives only the chains. Graders 12 and 13 were
added after the first blind run of this case, which found the dependent run and the units without being asked;
the skill now leads to both at stage 3 (`scripts/describe_graphs.py`).

**Testing blind.** An agent that is given this skill folder can list `evals/` and read what the graders expect. For
a test, give the agent a copy of the skill without this folder.

From the skill folder, with Claude Code 2.1.269 or later:

```bash
claude plugin eval . --scaffold --allow-tools Write,Edit,Bash
```

The two full studies need a Python environment with the package's dependencies, NetworkX and matplotlib, and take
much longer than the other two.
