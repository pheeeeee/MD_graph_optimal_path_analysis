# Known answers of the self-test study (tests/selftest.sh): the synthetic stiffness data of the test case
# full-study-stiffness-replicas. check_report.py runs this file as the numbers of a text. None of these values
# depends on the number of shuffles.
chk("pairs with a path, all runs", len(PAIRS), "912")
chk("median path length without ligand", PAIRS.d[PAIRS.condition == "apo"].median(), "6.326")
chk("median path length with ligand", PAIRS.d[PAIRS.condition == "ligand"].median(), "4.496")
chk("path stiffness at the median without ligand (pN/nm)", KBT / PAIRS.d[PAIRS.condition == "apo"].median(), "65")
chk("path stiffness at the median with ligand (pN/nm)", KBT / PAIRS.d[PAIRS.condition == "ligand"].median(), "92")
chk_range("run medians of the path length without ligand",
          [PAIRS.d[PAIRS.run == r].median() for r in RUNS_OF["apo"]], "5.802–6.826")
chk("paths through A2 Gln20 without ligand (%)", 100 * B_COND["apo"][NAME["A2 Gln20"]], "54.9")
chk_range("paths through A2 Gln20 in the three runs without ligand (%)",
          [100 * B_RUN[r][NAME["A2 Gln20"]] for r in RUNS_OF["apo"]], "50.5–62.5")
chk("paths through A2 Gln20 with ligand (%)", 100 * B_COND["ligand"][NAME["A2 Gln20"]], "2.1")
first = [NODES.label[v] for v in np.flatnonzero(B_RANK_RUN["ligand_r1"] == 1)]
claim("in ligand_r1 the first rank is shared by B2 Gly12, B2 Ser14 and B2 Trp19",
      sorted(first) == ["B2 Gly12", "B2 Ser14", "B2 Trp19"])
claim("each of the three lies on every path of ligand_r1",
      all(B_RUN["ligand_r1"][NAME[x]] == 1.0 for x in ("B2 Gly12", "B2 Ser14", "B2 Trp19")))
chk("A2 Gln20 loses with ligand by the rule of a change", CHANGES["ligand"][1][NAME["A2 Gln20"]], "−1")
m = EDGES["apo_r1"].merge(EDGES["ligand_r1"], on=["window", "node_i", "node_j"], suffixes=("_a", "_b"))
chk("edges of apo_r1, all windows", len(EDGES["apo_r1"]), "1,302")
chk("weights that apo_r1 and ligand_r1 share", int((m.length_a == m.length_b).sum()), "1,274")
chk("checks of the inputs and outputs", len(pd.read_csv(ROOT / "results/gcpaths_check/checks.csv")), "615")
