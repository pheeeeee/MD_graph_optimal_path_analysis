# Tutorial: a full gcpaths analysis on synthetic data

[walkthrough.ipynb](walkthrough.ipynb) runs every step of a gcpaths analysis, in the order of a real study, on a
synthetic pMHC–TCR–CD3-like residue network whose answer is known, and shows what each step finds: optimal paths, the
hop graph, source–target betweenness, router ranking, plain and stratified shuffle tests, router knockout, domain
routes and path maps, then the same analysis as command-line steps that write files and manifests.

The network (113 residues in 8 chains, 6 time windows; contacts from a short synthetic trajectory) comes in two runs
with the same contacts: `control`, whose correlations are drawn at random in every window, and `channel`, where in
addition one chain of contacts from a TCRβ source into CD3γ, the lane, is strongly correlated in every window. The
analyses should single out the lane in `channel` and nothing in particular in `control`; the notebook ends with a
table of what each step found.

[../demo.ipynb](../demo.ipynb) checks every formula on an 18-residue hand-made network; this notebook shows the
workflow.

Run it from this folder (about two minutes; needs matplotlib, networkx and MDAnalysis besides gcpaths):

```bash
jupyter nbconvert --to notebook --execute --inplace walkthrough.ipynb
```

It writes only to `outputs/` here (about 11 MB, ignored by git): the synthetic trajectory, the input tables of both
runs, the outputs of every command with their manifests, the mean positions and the maps.
