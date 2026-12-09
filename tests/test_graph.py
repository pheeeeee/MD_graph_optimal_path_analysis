import numpy as np
import pandas as pd
import pytest

import gcpaths as gp


def test_valid_graph_and_lengths():
    g = gp.WindowGraph(4, i=[0, 1, 2], j=[1, 2, 3], gc=[0.5, 0.25, 0.75], window=3)
    assert g.n_edges == 3 and g.window == 3 and g.n_nodes == 4
    np.testing.assert_array_equal(g.lengths("neg_ln_gc"), -np.log([0.5, 0.25, 0.75]))
    np.testing.assert_array_equal(g.lengths("unit"), [1.0, 1.0, 1.0])
    A = g.matrix(g.lengths("neg_ln_gc"))
    assert (A != A.T).nnz == 0 and A.nnz == 6
    assert A[0, 1] == A[1, 0] == -np.log(0.5)
    np.testing.assert_array_equal(g.degree(), [1, 2, 2, 1])


def test_matrix_keep_drops_edges():
    g = gp.WindowGraph(3, i=[0, 1], j=[1, 2], gc=[0.5, 0.5])
    A = g.matrix(g.lengths("unit"), keep=np.array([True, False]))
    assert A.nnz == 2 and A[1, 2] == 0


def test_inputs_are_copied_and_read_only():
    i = np.array([0, 1])
    g = gp.WindowGraph(3, i=i, j=[1, 2], gc=[0.5, 0.5])
    i[0] = 2
    assert g.i[0] == 0
    with pytest.raises(ValueError):
        g.i[0] = 1


@pytest.mark.parametrize("kwargs, err", [
    (dict(n_nodes=3, i=[1], j=[1], gc=[0.5]), ValueError),           # i == j
    (dict(n_nodes=3, i=[2], j=[1], gc=[0.5]), ValueError),           # i > j
    (dict(n_nodes=3, i=[0, 0], j=[1, 1], gc=[0.5, 0.6]), ValueError),  # duplicate edge
    (dict(n_nodes=3, i=[0], j=[3], gc=[0.5]), ValueError),           # node out of range
    (dict(n_nodes=3, i=[0], j=[1], gc=[0.0]), ValueError),           # gc = 0
    (dict(n_nodes=3, i=[0], j=[1], gc=[1.0]), ValueError),           # gc = 1
    (dict(n_nodes=3, i=[0], j=[1], gc=[np.nan]), ValueError),        # gc NaN
    (dict(n_nodes=3, i=[0.0], j=[1.0], gc=[0.5]), TypeError),        # float node ids
    (dict(n_nodes=3, i=[0, 1], j=[1], gc=[0.5]), ValueError),        # lengths differ
    (dict(n_nodes=0, i=[], j=[], gc=[]), ValueError),                # no nodes
    (dict(n_nodes=3, i=[0], j=[1], gc=[0.5], window=-1), ValueError),  # negative window
])
def test_invalid_graphs(kwargs, err):
    with pytest.raises(err):
        gp.WindowGraph(**kwargs)


def test_bad_lengths():
    g = gp.WindowGraph(3, i=[0, 1], j=[1, 2], gc=[0.5, 0.5])
    with pytest.raises(ValueError):
        g.lengths("hops")
    with pytest.raises(ValueError):
        g.matrix([1.0, 0.0])
    with pytest.raises(ValueError):
        g.matrix([1.0])


def test_graphs_from_edges_keeps_order():
    edges = pd.DataFrame({"window": [1, 0, 1, 0], "node_i": [2, 0, 0, 1], "node_j": [3, 1, 1, 2],
                          "gc": [0.1, 0.2, 0.3, 0.4]})
    gs = gp.graphs_from_edges(edges, 4)
    assert [g.window for g in gs] == [0, 1]
    np.testing.assert_array_equal(gs[0].i, [0, 1])
    np.testing.assert_array_equal(gs[1].i, [2, 0])
    np.testing.assert_array_equal(gs[1].gc, [0.1, 0.3])
    with pytest.raises(ValueError):
        gp.graphs_from_edges(edges.drop(columns="gc"), 4)
    with pytest.raises(TypeError):
        gp.graphs_from_edges(edges.assign(window=edges["window"].astype(float)), 4)


def test_edge_classes_by_part():
    g = gp.WindowGraph(4, i=[0, 1, 2], j=[1, 2, 3], gc=[0.5, 0.5, 0.5])
    np.testing.assert_array_equal(gp.edge_classes_by_part(g, ["A", "A", "B", "B"]), ["intra", "inter", "intra"])
    with pytest.raises(ValueError):
        gp.edge_classes_by_part(g, ["A", "B"])


@pytest.mark.parametrize("missing", [None, np.nan, ""])
def test_edge_classes_need_every_part(missing):
    g = gp.WindowGraph(3, i=[0, 1], j=[1, 2], gc=[0.5, 0.5])
    with pytest.raises(ValueError, match="part is missing"):
        gp.edge_classes_by_part(g, ["A", missing, "B"])


def test_fingerprint():
    def graph(n=3, i=(0, 1), j=(1, 2), gc=(0.5, 0.25), window=0):
        return gp.WindowGraph(n, i=list(i), j=list(j), gc=list(gc), window=window)
    assert graph().fingerprint() == graph().fingerprint()
    others = [graph(gc=(0.5, 0.26)), graph(i=(1, 0), j=(2, 1), gc=(0.25, 0.5)), graph(window=1), graph(n=4)]
    assert all(o.fingerprint() != graph().fingerprint() for o in others)
