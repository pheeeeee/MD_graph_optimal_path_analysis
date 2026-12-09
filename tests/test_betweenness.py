import numpy as np
import pytest
from conftest import endpoints, random_graph

import gcpaths as gp
from gcpaths import checks
from gcpaths.betweenness import pairs_per_node


@pytest.mark.parametrize("seed", range(6))
@pytest.mark.parametrize("length", ["neg_ln_gc", "unit"])
def test_counts_match_networkx_subset_betweenness(seed, length):
    g = random_graph(30, 0.1, seed)
    S, T = endpoints(30, 4, 5, seed + 1)
    b = gp.source_target_betweenness(g, S, T, length=length)
    mine = b[b.window == 0].sort_values("node")["count"].to_numpy()
    np.testing.assert_allclose(mine, checks.subset_betweenness(g, S, T, length), rtol=0, atol=1e-9)


def test_diamond_betweenness(diamond):
    b = gp.source_target_betweenness(diamond, [0], [3, 4, 5], length="unit")
    w0 = b[b.window == 0].set_index("node")
    # one reachable pair (0, 3); nodes 1 and 2 each carry half of its paths
    assert w0.loc[1, "betweenness"] == 0.5 and w0.loc[2, "betweenness"] == 0.5
    assert w0.loc[0, "n_pairs"] == 0 and np.isnan(w0.loc[0, "betweenness"])   # node 0 is the source of every pair
    assert w0.loc[3, "n_pairs"] == 0                                            # node 3 is the target of the pair
    assert w0.loc[6, "n_pairs"] == 1 and w0.loc[6, "betweenness"] == 0.0


def test_pairs_per_node_brute_force():
    rng = np.random.default_rng(0)
    S, T = np.array([0, 3, 5]), np.array([1, 2, 7, 9])
    R = rng.random((3, 4)) < 0.6
    n_pairs = pairs_per_node(R, S, T, 10)
    for v in range(10):
        expect = sum(R[a, b] for a, s in enumerate(S) for b, t in enumerate(T) if v not in (s, t))
        assert n_pairs[v] == expect


def test_run_rows_average_windows():
    gs = [random_graph(20, 0.12, s, window=w) for s, w in ((1, 0), (2, 1), (3, 2))]
    S, T = endpoints(20, 3, 3, 9)
    b = gp.source_target_betweenness(gs, S, T)
    per = np.vstack([b[b.window == w].sort_values("node")["betweenness"].to_numpy() for w in (0, 1, 2)])
    run = b[b.window == -1].sort_values("node")
    np.testing.assert_array_equal(run["betweenness"].to_numpy(), per.mean(axis=0))
    np.testing.assert_array_equal(run["n_pairs"].to_numpy(),
                                  sum(b[b.window == w].sort_values("node")["n_pairs"].to_numpy() for w in (0, 1, 2)))


def test_reuse_paths():
    g = random_graph(20, 0.12, 4)
    S, T = endpoints(20, 3, 3, 2)
    p = gp.optimal_paths(g, S, T, length="unit")
    assert gp.source_target_betweenness(g, S, T, length="unit", paths=p).equals(
        gp.source_target_betweenness(g, S, T, length="unit"))
    with pytest.raises(ValueError):
        gp.source_target_betweenness(g, S, T, length="neg_ln_gc", paths=p)
    other = random_graph(20, 0.12, 5)                         # same nodes and window index, other edges
    with pytest.raises(ValueError, match="different graphs"):
        gp.source_target_betweenness(other, S, T, length="unit", paths=p)
