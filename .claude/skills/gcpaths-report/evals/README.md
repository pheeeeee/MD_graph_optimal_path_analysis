# Test cases of the skill

Each folder is one case in the layout that `claude plugin eval` reads: `prompt.md` (the task as a user would type
it), `case.yaml` (what a good result looks like), `graders/` (one checkable statement per file), `files/` (the
inputs) and `place-files.sh` (copies the inputs into the working folder). They can also be read and run by hand.

| Case | Tests |
|---|---|
| `full-study-two-synthetic-runs` | the whole chain with correlation weights and two single runs, without a question to the user |
| `full-study-stiffness-replicas` | the whole chain with stiffness weights, replicas, a reference condition and unequal windows |
| `stiffness-weights-to-edge-length` | a request that covers one stage: how a stiffness becomes an edge length, and the input checks |
| `checks-user-summary-against-outputs` | text supplied by the user is checked statement by statement before it enters the report; two statements are false on purpose |

The data are synthetic. They are the two runs of the package tutorial (`tutorial/walkthrough.ipynb`): a network of
113 residues in 8 chains with 6 time windows, once with random correlations (`control`) and once with a planted
chain of strongly correlated contacts (`channel`). The second case uses the same network under neutral names, with
five runs made from the two by multiplying every correlation with a random factor, and with the correlation r
turned into a stiffness 414.1947 / (−ln r). The output tables of the last case were made with `scripts/run_all.sh`.

**Testing blind.** An agent that is given this skill folder can list `evals/` and read what the graders expect. For
a test, give the agent a copy of the skill without this folder.

From the skill folder, with Claude Code 2.1.269 or later:

```bash
claude plugin eval . --scaffold --allow-tools Write,Edit,Bash
```

The two full studies need a Python environment with the package's dependencies, NetworkX and matplotlib, and take
much longer than the other two.
