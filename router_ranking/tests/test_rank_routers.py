"""Router ranking: B recomputed with NetworkX, ranks by brute force from the definition, hand-made ties, the CLI."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # rank_routers.py (it puts ../src on the path)

import rank_routers as rr  # noqa: E402
import gcpaths as gp  # noqa: E402
from gcpaths import checks  # noqa: E402
from gcpaths.io import sha256  # noqa: E402

COLUMNS = ["rank", "node", "segid", "resid", "resname", *rr.VALUE_COLUMNS]


def random_graph(n, p, seed, window=0):
    """Connected random graph: a random spanning tree plus each other pair with probability p; gc in (0.05, 0.95)."""
    rng = np.random.default_rng(seed)
    edges = set()
    order = rng.permutation(n)
    for k in range(1, n):
        a, b = int(order[k]), int(order[rng.integers(0, k)])
        edges.add((min(a, b), max(a, b)))
    for a in range(n):
        for b in range(a + 1, n):
            if rng.random() < p:
                edges.add((a, b))
    edges = sorted(edges)
    i = np.array([e[0] for e in edges])
    j = np.array([e[1] for e in edges])
    return gp.WindowGraph(n, i, j, rng.uniform(0.05, 0.95, len(edges)), window)


def node_table(n):
    """Nodes 0 .. n-1 as residues 101 .. of chains A and B."""
    return pd.DataFrame({"node": np.arange(n), "segid": ["A" if v < n // 2 else "B" for v in range(n)],
                         "resid": 101 + np.arange(n), "resname": "GLY"})


def independent_B(graphs, S, T, length):
    """Run value of B: NetworkX subset betweenness over the number of pairs with a path that do not end at v
    (brute force), mean over windows."""
    n = graphs[0].n_nodes
    per_window = []
    for g in graphs:
        C = checks.subset_betweenness(g, S, T, length)
        reach = [(s, t) for s in S for t in T if t in checks.distances(g, int(s), length)]
        n_pairs = np.array([sum(v != s and v != t for s, t in reach) for v in range(n)])
        per_window.append(np.where(n_pairs > 0, C / np.maximum(n_pairs, 1), np.nan))
    return np.mean(per_window, axis=0)


def brute_force_ranks(B, S, T, top, eps=1e-12):
    """{node: rank} from the definition: candidates are no endpoint and have B > eps; rank = 1 + number of
    candidates with B larger by more than eps; ranks <= top are kept."""
    ends = {int(v) for v in S} | {int(v) for v in T}
    cand = [v for v in range(len(B)) if v not in ends and np.isfinite(B[v]) and B[v] > eps]
    ranks = {v: 1 + sum(B[u] > B[v] + eps for u in cand) for v in cand}
    return {v: r for v, r in ranks.items() if r <= top}


@pytest.mark.parametrize("seed", range(6))
@pytest.mark.parametrize("length", ["neg_ln_gc", "unit"])
def test_ranks_match_independent_recomputation(seed, length):
    n = 40
    graphs = [random_graph(n, 0.06, 10 * seed + w, window=w) for w in range(3)]
    perm = np.random.default_rng(seed).permutation(n)
    S, T = perm[:4], perm[4:9]
    out = rr.top_routers(graphs, S, T, node_table(n), top=8, length=length)
    B = independent_B(graphs, S, T, length)
    assert dict(zip(out["node"].tolist(), out["rank"].tolist())) == brute_force_ranks(B, S, T, 8)
    assert np.abs(out["betweenness"].to_numpy() - B[out["node"].to_numpy()]).max() <= 1e-12
    names = node_table(n).set_index("node")
    assert (out["resid"].to_numpy() == names.loc[out["node"], "resid"].to_numpy()).all()
    assert (out["segid"].to_numpy() == names.loc[out["node"], "segid"].to_numpy()).all()
    assert out["rank"].is_monotonic_increasing and list(out.columns) == COLUMNS


def test_ties_share_a_rank_and_the_cutoff_keeps_ties():
    # 0 - 1 - {2, 3} - 4 - 5 with equal gc: two optimal paths, 0-1-2-4-5 and 0-1-3-4-5
    g = gp.WindowGraph(6, i=[0, 1, 1, 2, 3, 4], j=[1, 2, 3, 4, 4, 5], gc=[0.8] * 6)
    nodes = node_table(6)
    full = rr.top_routers(g, [0], [5], nodes, top=10)
    assert full[["rank", "node"]].values.tolist() == [[1, 1], [1, 4], [3, 2], [3, 3]]
    assert full["betweenness"].tolist() == [1.0, 1.0, 0.5, 0.5]
    assert rr.top_routers(g, [0], [5], nodes, top=1)["node"].tolist() == [1, 4]          # 2 rows for top = 1
    assert rr.top_routers(g, [0], [5], nodes, top=2)["node"].tolist() == [1, 4]          # next rank is 3
    assert rr.top_routers(g, [0], [5], nodes, top=3)["node"].tolist() == [1, 4, 2, 3]


def test_endpoints_zero_and_undefined_values_are_not_ranked():
    # path 0 - 1 - 2 - 3 - 4, sources 0 and 1, target 3: source 1 relays the path of source 0 (B = 1) but is a
    # source; node 4 lies beyond the target (B = 0)
    g0 = gp.WindowGraph(5, i=[0, 1, 2, 3], j=[1, 2, 3, 4], gc=[0.9, 0.8, 0.7, 0.6], window=0)
    run = gp.source_target_betweenness(g0, [0, 1], [3]).query("window == -1").set_index("node")["betweenness"]
    assert run[1] == 1.0 and run[4] == 0.0
    out = rr.top_routers(g0, [0, 1], [3], node_table(5))
    assert out[["rank", "node"]].values.tolist() == [[1, 2]]
    # a second window in which the target has no edge: no pair has a path, B is undefined for every node
    g1 = gp.WindowGraph(5, i=[0, 1], j=[1, 2], gc=[0.9, 0.8], window=1)
    empty = rr.top_routers([g0, g1], [0, 1], [3], node_table(5))
    assert empty.empty and list(empty.columns) == COLUMNS


def test_windows_on_path():
    # diamond 0 - {1, 2} - 3: window 0 routes through 1, window 1 through 2
    g0 = gp.WindowGraph(4, i=[0, 0, 1, 2], j=[1, 2, 3, 3], gc=[0.9, 0.5, 0.9, 0.5], window=0)
    g1 = gp.WindowGraph(4, i=[0, 0, 1, 2], j=[1, 2, 3, 3], gc=[0.5, 0.9, 0.5, 0.9], window=1)
    out = rr.top_routers([g0, g1], [0], [3], node_table(4))
    assert out[["rank", "node", "betweenness", "n_windows_on_path", "n_windows"]].values.tolist() == [
        [1, 1, 0.5, 1, 2], [1, 2, 0.5, 1, 2]]


def test_saved_betweenness_table_and_reused_paths(tmp_path):
    graphs = [random_graph(30, 0.1, s, window=w) for s, w in ((3, 0), (4, 1))]
    S, T, nodes = [0, 1, 2], [27, 28, 29], node_table(30)
    want = rr.top_routers(graphs, S, T, nodes, top=5)
    gp.source_target_betweenness(graphs, S, T).to_parquet(tmp_path / "betweenness.parquet")
    saved = rr.rank_routers(pd.read_parquet(tmp_path / "betweenness.parquet"), nodes, S, T, top=5)
    pd.testing.assert_frame_equal(saved, want)
    reused = rr.top_routers(graphs, S, T, nodes, top=5, paths=gp.optimal_paths(graphs, S, T))
    pd.testing.assert_frame_equal(reused, want)


def test_validation():
    g = gp.WindowGraph(4, i=[0, 0, 1, 2], j=[1, 2, 3, 3], gc=[0.9, 0.5, 0.9, 0.5])
    nodes = node_table(4)
    for top in (0, -1, 2.5, True):
        with pytest.raises(ValueError, match="top"):
            rr.top_routers(g, [0], [3], nodes, top=top)
    with pytest.raises(ValueError, match="lacks the residue columns"):
        rr.top_routers(g, [0], [3], nodes.drop(columns="resname"))
    with pytest.raises(ValueError, match="clash"):
        rr.top_routers(g, [0], [3], nodes, residue_columns=["segid", "rank"])
    with pytest.raises(ValueError, match="numbered"):
        rr.top_routers(g, [0], [3], nodes.assign(node=[0, 1, 2, 5]))
    with pytest.raises(ValueError, match="rows but the graphs have"):
        rr.top_routers(g, [0], [3], node_table(5))
    with pytest.raises(ValueError, match="eps"):
        rr.top_routers(g, [0], [3], nodes, eps=-1.0)
    with pytest.raises(ValueError, match="disjoint"):
        rr.top_routers(g, [0, 3], [3], nodes)
    B = gp.source_target_betweenness(g, [0], [3])
    with pytest.raises(ValueError, match="run row"):
        rr.rank_routers(B[B["window"] >= 0], nodes, [0], [3])


def test_command_line(tmp_path):
    graphs = [random_graph(25, 0.12, s, window=w) for s, w in ((5, 0), (6, 1))]
    edges = pd.concat([pd.DataFrame({"window": g.window, "node_i": g.i, "node_j": g.j, "gc": g.gc}) for g in graphs])
    edges.to_parquet(tmp_path / "edges.parquet", index=False)
    node_table(25).to_csv(tmp_path / "nodes.csv", index=False)
    pd.DataFrame({"node": [0, 1, 22, 23, 24], "role": ["source"] * 2 + ["target"] * 3}).to_csv(
        tmp_path / "endpoints.csv", index=False)
    out = tmp_path / "out"
    args = ["--edges", str(tmp_path / "edges.parquet"), "--nodes", str(tmp_path / "nodes.csv"),
            "--endpoints", str(tmp_path / "endpoints.csv"), "--out", str(out), "--top", "5"]
    assert rr.main(args) == 0
    got = pd.read_csv(out / "top_routers.csv", float_precision="round_trip")
    pd.testing.assert_frame_equal(got, rr.top_routers(graphs, [0, 1], [22, 23, 24], node_table(25), top=5))
    man = json.loads((out / "manifest.json").read_text())
    assert man["command"] == "rank_routers" and man["config"]["top"] == 5 and man["config"]["length"] == "neg_ln_gc"
    assert man["outputs"]["top_routers.csv"]["sha256"] == sha256(out / "top_routers.csv")
    assert man["script"]["sha256"] == sha256(Path(rr.__file__))
    assert man["results"]["n_rows"] == len(got)
    with pytest.raises(SystemExit):                     # earlier outputs are kept
        rr.main(args)
    assert rr.main(args + ["--overwrite", "--length", "unit", "--residue-columns", "segid,resid"]) == 0
    hop = pd.read_csv(out / "top_routers.csv", float_precision="round_trip")
    assert list(hop.columns) == ["rank", "node", "segid", "resid", *rr.VALUE_COLUMNS]
    pd.testing.assert_frame_equal(hop, rr.top_routers(graphs, [0, 1], [22, 23, 24], node_table(25), top=5,
                                                      length="unit", residue_columns=["segid", "resid"]))
    with pytest.raises(ValueError, match="lacks the residue columns"):
        rr.main(args + ["--overwrite", "--residue-columns", "segid,chain"])
