from collections import Counter

import numpy as np
import pytest
from conftest import endpoints, random_graph

import gcpaths as gp
from gcpaths import checks


def _row(res, s, t, window=0):
    p = res.pairs
    return p[(p.window == window) & (p.source == s) & (p.target == t)].iloc[0]


def test_diamond_ties_and_unreachable(diamond):
    res = gp.optimal_paths(diamond, [0], [3, 4, 5], length="unit")
    r = _row(res, 0, 3)
    assert r.reachable and r.length == 2 and r.n_steps == 2 and r.n_shortest_paths == 2 and r.n_dag_nodes == 4
    assert list(r.path) in ([0, 1, 3], [0, 2, 3])
    f = res.fractions.set_index("node")["fraction"]
    assert f.to_dict() == {0: 1.0, 1: 0.5, 2: 0.5, 3: 1.0}
    assert _row(res, 0, 4).unreachable_reason == "target has no edge in this window"
    assert _row(res, 0, 5).unreachable_reason == "different component"
    assert np.isnan(_row(res, 0, 5).length) and _row(res, 0, 5).n_steps == -1 and list(_row(res, 0, 5).path) == []
    src = gp.optimal_paths(diamond, [4], [3], length="unit")
    assert _row(src, 4, 3).unreachable_reason == "source has no edge in this window"


def test_edge_not_longer_than_tolerance_is_rejected():
    # 0-1-3 and 0-2-3 tie; the 1-2 edge (gc 1 - 1e-13) is shorter than the tie tolerance, so 0-1-2-3 would tie too
    g = gp.WindowGraph(4, i=[0, 0, 1, 1, 2], j=[1, 2, 2, 3, 3], gc=[0.5, 0.5, 1 - 1e-13, 0.5, 0.5])
    with pytest.raises(ValueError, match="tie tolerance"):
        gp.optimal_paths(g, [0], [3])
    # tight edges 1 -> 3 and 3 -> 1 formed a cycle in which the representative-path walk looped forever
    g = gp.WindowGraph(4, i=[1, 0, 1], j=[3, 3, 2], gc=[1 - 1e-10, 0.5, 0.5])
    with pytest.raises(ValueError, match="tie tolerance"):
        gp.optimal_paths(g, [0], [2])


def _graph(length):
    return gp.WindowGraph(1 + max(max(e) for e in length), i=[e[0] for e in length], j=[e[1] for e in length],
                          gc=np.exp(-np.array(list(length.values()))))


def test_near_tie_is_decided_the_same_way_everywhere():
    # branches 1-2-4 and 1-3-4 differ by 5e-9; the window's tolerance is 1e-9 * D = 1.05e-8 (D = d(0,5) = 10.5), so
    # they tie when counted from the source, from the target and in the on-path test alike
    g = _graph({(0, 1): 0.1, (1, 2): 0.2, (2, 4): 0.2, (1, 3): 0.2, (3, 4): 0.2 + 5e-9, (4, 5): 10.0})
    p = gp.optimal_paths(g, [0], [5])
    assert p.tie_tol == (1e-9 * p.pairs["length"].iloc[0],)
    assert p.pairs["n_shortest_paths"].tolist() == [2]
    assert dict(zip(p.fractions.node, p.fractions.fraction)) == {0: 1.0, 1: 1.0, 2: 0.5, 3: 0.5, 4: 1.0, 5: 1.0}
    s = gp.shuffle_test(g, [0], [5], n_shuffles=2, key="k")
    np.testing.assert_array_equal(s.C_obs[0], [0, 1, 0.5, 0.5, 1, 0])
    assert gp.optimal_paths(g, [0], [5], tol=1e-10).pairs["n_shortest_paths"].tolist() == [1]   # 5e-9 > 1.05e-9
    # d(0,2) = d(3,1) = 0.9 < 1 < d(0,3) = 1.3: the detour 1-4-2, longer by 1.2e-9 <= 1.3e-9, ties as well (it used to
    # be "no tie" when counting from either end but "on a shortest path" in the on-path test, giving node 4 f = 1)
    g = _graph({(0, 1): 0.4, (1, 2): 0.5, (2, 3): 0.4, (1, 4): 0.25, (2, 4): 0.25 + 1.2e-9})
    p = gp.optimal_paths(g, [0], [3])
    assert p.pairs["n_shortest_paths"].tolist() == [2]
    assert dict(zip(p.fractions.node, p.fractions.fraction)) == {0: 1.0, 1: 1.0, 2: 1.0, 3: 1.0, 4: 0.5}
    ko = gp.router_knockout(g, [0], [3], keep_pairs=True)
    assert set(ko.pairs.node) == {1, 2, 4} and (ko.pairs.set_index("node").loc[4, "delta"] == 0.0)


def test_tolerance_range(diamond):
    for tol in (-1e-9, 2e-6, np.nan):
        with pytest.raises(ValueError):
            gp.optimal_paths(diamond, [0], [3], tol=tol)
    assert gp.optimal_paths(diamond, [0], [3], tol=0, length="unit").pairs["n_shortest_paths"].tolist() == [2]


def test_weighted_equal_gc_ties(diamond):
    r = _row(gp.optimal_paths(diamond, [0], [3]), 0, 3)
    assert r.n_shortest_paths == 2 and r.length == pytest.approx(-2 * np.log(0.8), abs=1e-15)
    assert r.gc_length == pytest.approx(r.length, abs=1e-15) and r.min_gc == 0.8


@pytest.mark.parametrize("seed", range(6))
@pytest.mark.parametrize("length", ["neg_ln_gc", "unit"])
def test_distances_match_networkx(seed, length):
    g = random_graph(30, 0.1, seed)
    S, T = endpoints(30, 3, 4, seed + 100)
    res = gp.optimal_paths(g, S, T, length=length)
    for s in S:
        ref = checks.distances(g, int(s), length)
        for t in T:
            r = _row(res, s, t)
            assert r.reachable
            assert abs(r.length - ref[int(t)]) <= 1e-12
            on = res.fractions[(res.fractions.source == s) & (res.fractions.target == t)]
            for v, dv in zip(on.node, on.dist_from_source):
                assert abs(dv - ref[int(v)]) <= 1e-12


@pytest.mark.parametrize("seed", range(6))
def test_unit_counts_and_fractions_match_enumeration(seed):
    g = random_graph(24, 0.15, seed)
    S, T = endpoints(24, 3, 3, seed + 7)
    res = gp.optimal_paths(g, S, T, length="unit", seed=seed)
    for s in S:
        for t in T:
            r = _row(res, s, t)
            allp = checks.all_shortest_paths(g, int(s), int(t), "unit")
            assert r.n_shortest_paths == len(allp)
            assert list(r.path) in allp
            cnt = Counter(v for p in allp for v in p)
            on = res.fractions[(res.fractions.source == s) & (res.fractions.target == t)]
            assert set(on.node) == set(cnt)
            for v, f in zip(on.node, on.fraction):
                assert abs(f - cnt[v] / len(allp)) <= 1e-12
            for layer, grp in on.groupby("dist_from_source"):
                assert abs(grp.fraction.sum() - 1.0) <= 1e-12        # each layer carries every path once


@pytest.mark.parametrize("seed", range(6))
def test_weighted_unique_paths_match_networkx(seed):
    g = random_graph(30, 0.1, seed)
    S, T = endpoints(30, 3, 4, seed + 50)
    res = gp.optimal_paths(g, S, T)
    for s in S:
        for t in T:
            r = _row(res, s, t)
            assert r.n_shortest_paths == 1
            allp = checks.all_shortest_paths(g, int(s), int(t))
            assert allp == [list(r.path)]
            assert abs(r.gc_length - r.length) <= 1e-12
            on = res.fractions[(res.fractions.source == s) & (res.fractions.target == t)]
            assert set(on.node) == set(r.path) and (on.fraction == 1.0).all()


@pytest.mark.parametrize("seed", range(8))
def test_weighted_ties_match_brute_force(seed):
    g = random_graph(8, 0.35, seed, gc_values=[0.5, 0.25])      # few distinct lengths -> equally long paths
    S, T = endpoints(8, 2, 2, seed)
    res = gp.optimal_paths(g, S, T)
    L = g.lengths("neg_ln_gc")
    for s in S:
        for t in T:
            r = _row(res, s, t)
            allp = checks.simple_paths_within(g, int(s), int(t), L, res.tie_tol[0])
            assert r.n_shortest_paths == len(allp)
            assert list(r.path) in allp
            cnt = Counter(v for p in allp for v in p)
            on = res.fractions[(res.fractions.source == s) & (res.fractions.target == t)]
            assert dict(zip(on.node, on.fraction)) == pytest.approx({v: c / len(allp) for v, c in cnt.items()},
                                                                    abs=1e-12)


def test_bellman_certificate():
    from scipy.sparse.csgraph import dijkstra
    g = random_graph(30, 0.1, 3)
    L = g.lengths("neg_ln_gc")
    d = dijkstra(g.matrix(L), directed=False, indices=[0])[0]
    assert checks.bellman_violation(g, d, L) <= 1e-12
    d[5] += 1.0
    assert checks.bellman_violation(g, d, L) > 0.5


def test_seed_changes_only_representative_path():
    g = random_graph(24, 0.15, 11)
    S, T = endpoints(24, 3, 3, 3)
    a = gp.optimal_paths(g, S, T, length="unit", seed=0)
    b = gp.optimal_paths(g, S, T, length="unit", seed=1)
    c = gp.optimal_paths(g, S, T, length="unit", seed=0)
    own = ["path", "gc_length", "min_gc"]                 # properties of the representative path itself
    cols = [c_ for c_ in a.pairs.columns if c_ not in own]
    assert a.pairs[cols].equals(b.pairs[cols]) and a.fractions.equals(b.fractions)
    assert a.pairs[own].equals(c.pairs[own])               # same seed: same draw
    assert a.pairs["path"].tolist() != b.pairs["path"].tolist()


def test_edge_order_does_not_change_results():
    g = random_graph(24, 0.15, 5)
    perm = np.random.default_rng(0).permutation(g.n_edges)
    h = gp.WindowGraph(g.n_nodes, g.i[perm], g.j[perm], g.gc[perm], g.window)
    S, T = endpoints(24, 3, 3, 1)
    a, b = gp.optimal_paths(g, S, T, length="unit"), gp.optimal_paths(h, S, T, length="unit")
    cols = ["window", "source", "target", "reachable", "length", "n_steps", "n_shortest_paths", "n_dag_nodes"]
    assert a.pairs[cols].equals(b.pairs[cols])
    assert a.fractions.equals(b.fractions)


def test_several_windows():
    gs = [random_graph(20, 0.1, s, window=w) for s, w in ((1, 0), (2, 1), (3, 5))]
    S, T = endpoints(20, 2, 3, 0)
    res = gp.optimal_paths(gs, S, T)
    assert res.windows == (0, 1, 5) and len(res.pairs) == 3 * 2 * 3
    single = gp.optimal_paths(gs[2], S, T)
    cols = [c for c in res.pairs.columns if c != "path"]
    assert res.pairs[res.pairs.window == 5][cols].reset_index(drop=True).equals(single.pairs[cols])
    assert res.reachable(5).shape == (2, 3)
    with pytest.raises(KeyError):
        res.reachable(2)


@pytest.mark.parametrize("args, err", [
    (([0, 1], [1, 2]), ValueError),        # overlap
    (([0, 0], [1]), ValueError),           # duplicate
    (([0], [99]), ValueError),             # out of range
    (([], [1]), ValueError),               # empty
    (([0.0], [1]), TypeError),             # float ids
])
def test_endpoint_validation(diamond, args, err):
    with pytest.raises(err):
        gp.optimal_paths(diamond, *args)


def test_parameter_validation(diamond):
    with pytest.raises(ValueError):
        gp.optimal_paths(diamond, [0], [3], length="hops")
    with pytest.raises(ValueError):
        gp.optimal_paths(diamond, [0], [3], tol=-1)
    with pytest.raises(ValueError):
        gp.optimal_paths(diamond, [0], [3], seed=-1)
    with pytest.raises(ValueError):
        gp.optimal_paths([diamond, diamond], [0], [3])      # same window twice
