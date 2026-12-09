import json

import numpy as np
import pandas as pd
import pytest
from conftest import random_graph

import gcpaths as gp
from gcpaths.cli import main


@pytest.fixture
def tables(tmp_path):
    gs = [random_graph(16, 0.15, s, window=w) for s, w in ((1, 0), (2, 1))]
    edges = pd.concat([pd.DataFrame({"window": g.window, "node_i": g.i, "node_j": g.j, "gc": g.gc}) for g in gs])
    edges.to_csv(tmp_path / "edges.csv", index=False)
    nodes = pd.DataFrame({"node": np.arange(16), "part": ["A"] * 8 + ["B"] * 8,
                          "domain": [f"d{v % 3}" for v in range(16)],
                          "module": [""] * 12 + ["m1", "m1", "m2", "m2"]})
    nodes.to_csv(tmp_path / "nodes.csv", index=False)
    ends = pd.DataFrame({"node": [0, 1, 12, 13, 14, 15], "role": ["source"] * 2 + ["target"] * 4,
                         "group": ["", "", "g1", "g1", "g2", "g2"]})
    ends.to_csv(tmp_path / "endpoints.csv", index=False)
    common = ["--edges", str(tmp_path / "edges.csv"), "--nodes", str(tmp_path / "nodes.csv"),
              "--endpoints", str(tmp_path / "endpoints.csv")]
    return tmp_path, gs, common


def test_paths_command_matches_api(tables):
    tmp, gs, common = tables
    assert main(["paths", *common, "--out", str(tmp / "p"), "--length", "unit", "--seed", "3"]) == 0
    got = pd.read_parquet(tmp / "p" / "optimal_paths.parquet")
    ref = gp.optimal_paths(gs, [0, 1], [12, 13, 14, 15], length="unit", seed=3)
    assert got.drop(columns="path").equals(ref.pairs.drop(columns="path"))
    assert [list(x) for x in got.path] == ref.pairs.path.tolist()
    man = json.loads((tmp / "p" / "manifest.json").read_text())
    assert man["command"] == "paths" and man["config"] == {"length": "unit", "tol": 1e-9, "seed": 3}
    assert set(man["outputs"]) == {"optimal_paths.parquet", "path_fractions.parquet"}
    with pytest.raises(SystemExit):                       # refuses to overwrite
        main(["paths", *common, "--out", str(tmp / "p")])
    assert main(["paths", *common, "--out", str(tmp / "p"), "--overwrite"]) == 0


def test_other_commands(tables):
    tmp, gs, common = tables
    assert main(["betweenness", *common, "--out", str(tmp / "b")]) == 0
    assert main(["shuffle", *common, "--out", str(tmp / "s"), "--n-shuffles", "4", "--key", "toy", "--stratify",
                 "--check-exact", "1"]) == 0
    assert main(["knockout", *common, "--out", str(tmp / "k"), "--keep-pairs"]) == 0
    assert main(["routes", *common, "--out", str(tmp / "r"), "--length", "unit"]) == 0
    b = pd.read_parquet(tmp / "b" / "betweenness.parquet")
    assert b.equals(gp.source_target_betweenness(gs, [0, 1], [12, 13, 14, 15]))
    s = pd.read_parquet(tmp / "s" / "shuffle_residues.parquet")
    classes = [gp.edge_classes_by_part(g, ["A"] * 8 + ["B"] * 8) for g in gs]
    ref = gp.shuffle_test(gs, [0, 1], [12, 13, 14, 15], n_shuffles=4, key="toy", edge_classes=classes)
    assert s.equals(ref.residues)
    with np.load(tmp / "s" / "shuffle_null.npz") as z:
        np.testing.assert_array_equal(z["C_null"], ref.C_null)
    man = json.loads((tmp / "s" / "manifest.json").read_text())
    assert "n_exact" not in man["config"] and man["results"] == {"n_exact": ref.n_exact}
    with pytest.raises(SystemExit):                       # --key (the run name) is required
        main(["shuffle", *common, "--out", str(tmp / "s2"), "--n-shuffles", "4"])
    k = pd.read_parquet(tmp / "k" / "knockout_run.parquet")
    assert set(k.group) == {"g1", "g2", "all"}
    assert (tmp / "k" / "knockout_pairs.parquet").exists()
    e = pd.read_parquet(tmp / "r" / "entry_mean.parquet")
    run = e[(e.window == -1) & (e.group == "all")]
    assert run.mean_share.sum() == pytest.approx(1.0)


def test_bad_inputs(tables, tmp_path):
    tmp, gs, common = tables
    pd.DataFrame({"node": [0, 2]}).to_csv(tmp_path / "gap.csv", index=False)
    with pytest.raises(SystemExit):
        main(["paths", "--edges", str(tmp / "edges.csv"), "--nodes", str(tmp_path / "gap.csv"),
              "--endpoints", str(tmp / "endpoints.csv"), "--out", str(tmp / "x")])
    pd.DataFrame({"node": [0, 12], "role": ["source", "sink"]}).to_csv(tmp_path / "bad_roles.csv", index=False)
    with pytest.raises(SystemExit):
        main(["paths", "--edges", str(tmp / "edges.csv"), "--nodes", str(tmp / "nodes.csv"),
              "--endpoints", str(tmp_path / "bad_roles.csv"), "--out", str(tmp / "y")])


def test_target_groups_for_all_targets_or_none(tables):
    tmp, gs, common = tables
    args = ["knockout", "--edges", str(tmp / "edges.csv"), "--nodes", str(tmp / "nodes.csv"), "--endpoints"]
    ends = pd.read_csv(tmp / "endpoints.csv")
    ends.loc[ends["node"] == 15, "group"] = np.nan
    ends.to_csv(tmp / "partial.csv", index=False)
    with pytest.raises(SystemExit):                       # one target without a group
        main([*args, str(tmp / "partial.csv"), "--out", str(tmp / "k1")])
    ends["group"] = np.nan
    ends.to_csv(tmp / "none.csv", index=False)
    assert main([*args, str(tmp / "none.csv"), "--out", str(tmp / "k2")]) == 0
    assert set(pd.read_parquet(tmp / "k2" / "knockout_run.parquet").group) == {"all"}
