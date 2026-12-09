import zlib

import numpy as np
import pytest
from conftest import endpoints, random_graph

import gcpaths as gp
from gcpaths.betweenness import counts_from_fractions
from gcpaths.shuffle import window_counts


def test_permutation_formula_and_properties():
    p = gp.permutation(50, 3, "run-a", 2, 7)
    ref = np.random.Generator(np.random.PCG64(np.random.SeedSequence([3, zlib.crc32(b"run-a"), 2, 7]))).permutation(50)
    np.testing.assert_array_equal(p, ref)
    np.testing.assert_array_equal(np.sort(p), np.arange(50))
    np.testing.assert_array_equal(p, gp.permutation(50, 3, "run-a", 2, 7))
    assert not np.array_equal(p, gp.permutation(50, 3, "run-a", 2, 8))
    assert not np.array_equal(p, gp.permutation(50, 3, "run-b", 2, 7))


def test_stratified_permutation_keeps_classes():
    classes = np.array(["intra", "inter"] * 20 + ["intra"] * 5)
    p = gp.permutation(classes.size, 0, "k", 0, 0, classes)
    np.testing.assert_array_equal(classes[p], classes)
    np.testing.assert_array_equal(np.sort(p), np.arange(classes.size))
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([0, zlib.crc32(b"k"), 0, 0])))
    ref = np.empty(classes.size, dtype=np.int64)
    for c in ("inter", "intra"):                               # classes in sorted order
        idx = np.flatnonzero(classes == c)
        ref[idx] = idx[rng.permutation(idx.size)]
    np.testing.assert_array_equal(p, ref)


@pytest.mark.parametrize("gc_values", [None, [0.5, 0.25]])
def test_tree_walk_equals_exact_counting(gc_values):
    g = random_graph(26, 0.15, 4, gc_values=gc_values)
    S, T = endpoints(26, 3, 4, 2)
    L = g.lengths("neg_ln_gc")
    d1, c1, tree = window_counts(g, L, S, T, 1e-9)
    d2, c2, _ = window_counts(g, L, S, T, 1e-9, exact=True)
    np.testing.assert_array_equal(d1, d2)
    np.testing.assert_allclose(c1, c2, rtol=0, atol=1e-9)
    assert tree == (gc_values is None)               # ties force the exact method


def test_observed_and_null_values_against_direct_computation():
    gs = [random_graph(22, 0.12, s, window=w) for s, w in ((1, 0), (2, 1))]
    S, T = endpoints(22, 3, 4, 5)
    res = gp.shuffle_test(gs, S, T, n_shuffles=6, seed=1, key="toy", check_exact=2)
    b = gp.source_target_betweenness(gs, S, T)
    for k, g in enumerate(gs):
        obs = res.residues[res.residues.window == g.window].sort_values("node")["B_obs"].to_numpy()
        np.testing.assert_allclose(obs, b[b.window == g.window].sort_values("node")["betweenness"].to_numpy(),
                                   rtol=0, atol=1e-12, equal_nan=True)
        for m in range(res.n_shuffles):                 # shuffle m = the graph with gc permuted the same way
            perm = gp.permutation(g.n_edges, 1, "toy", g.window, m)
            h = gp.WindowGraph(g.n_nodes, g.i, g.j, g.gc[perm], g.window)
            p = gp.optimal_paths(h, S, T)
            np.testing.assert_allclose(res.C_null[k, m], counts_from_fractions(p.fractions, g.window, g.n_nodes),
                                       rtol=0, atol=1e-9)
            lengths = p.pairs.set_index(["source", "target"])["length"]
            for a, s in enumerate(S):
                for c, t in enumerate(T):
                    assert res.D_null[k, m, a, c] == lengths[(s, t)]
    run = res.residues[res.residues.window == -1].sort_values("node")
    B_null = np.where(res.n_pairs[:, None, :] > 0, res.C_null / res.n_pairs[:, None, :], np.nan)
    np.testing.assert_array_equal(run["B_null_mean"].to_numpy(), B_null.mean(axis=0).mean(axis=0))
    assert ((run.p_high > 0) & (run.p_high <= 1)).all()
    assert res.pairs.reachable.all() and ((res.pairs.p_shorter > 0) & (res.pairs.p_shorter <= 1)).all()


def test_reproducible_and_key_dependent():
    g = random_graph(20, 0.12, 8)
    S, T = endpoints(20, 2, 3, 1)
    a = gp.shuffle_test(g, S, T, n_shuffles=4, key="x")
    b = gp.shuffle_test(g, S, T, n_shuffles=4, key="x")
    c = gp.shuffle_test(g, S, T, n_shuffles=4, key="y")
    np.testing.assert_array_equal(a.C_null, b.C_null)
    assert a.residues.equals(b.residues) and a.pairs.equals(b.pairs)
    assert not np.array_equal(a.D_null, c.D_null)


def test_stratified_shuffle_keeps_class_lengths():
    g = random_graph(24, 0.12, 6)
    part = np.array(["A"] * 12 + ["B"] * 12)
    classes = gp.edge_classes_by_part(g, part)
    S, T = endpoints(24, 2, 3, 3)
    res = gp.shuffle_test(g, S, T, n_shuffles=5, key="k", edge_classes=[classes])
    assert res.stratified
    L = g.lengths("neg_ln_gc")
    for m in range(5):
        perm = gp.permutation(g.n_edges, 0, "k", 0, m, classes)
        for c in ("inter", "intra"):
            np.testing.assert_array_equal(np.sort(L[perm][classes == c]), np.sort(L[classes == c]))
    single = gp.shuffle_test(g, S, T, n_shuffles=5, key="k", edge_classes=[np.array(["one"] * g.n_edges)])
    plain = gp.shuffle_test(g, S, T, n_shuffles=5, key="k")
    np.testing.assert_array_equal(single.C_null, plain.C_null)     # one class = plain shuffle


def test_shuffle_validation(diamond):
    with pytest.raises(ValueError):
        gp.shuffle_test(diamond, [0], [3], n_shuffles=1, key="k")
    with pytest.raises(ValueError):
        gp.shuffle_test(diamond, [0], [3], n_shuffles=3, key="k", edge_classes=[np.array(["a"])])
    with pytest.raises(TypeError):
        gp.shuffle_test(diamond, [0], [3], n_shuffles=3, key=5)
    with pytest.raises(TypeError):                         # the run name is required ...
        gp.shuffle_test(diamond, [0], [3], n_shuffles=3)
    with pytest.raises(ValueError):                        # ... and may not be empty
        gp.shuffle_test(diamond, [0], [3], n_shuffles=3, key="")
