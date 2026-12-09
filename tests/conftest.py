"""Shared test graphs."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))   # run the tests without installing

import gcpaths as gp  # noqa: E402


def random_graph(n, p, seed, window=0, gc_values=None):
    """Connected random graph: a random spanning tree plus each other pair with probability p.

    gc is uniform in (0.05, 0.95), or drawn from ``gc_values`` (to create equally long paths).
    """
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
    rng.shuffle(edges)                                  # arbitrary edge order, as in real tables
    i = np.array([e[0] for e in edges])
    j = np.array([e[1] for e in edges])
    gc = rng.uniform(0.05, 0.95, len(edges)) if gc_values is None else rng.choice(gc_values, len(edges))
    return gp.WindowGraph(n, i, j, gc, window)


def endpoints(n, n_sources, n_targets, seed):
    rng = np.random.default_rng(seed)
    nodes = rng.permutation(n)
    return nodes[:n_sources], nodes[n_sources:n_sources + n_targets]


@pytest.fixture
def diamond():
    """0-{1,2}-3 with equal gc (two equally short paths), node 4 without edges, 5-6 a separate component."""
    return gp.WindowGraph(7, i=[0, 0, 1, 2, 5], j=[1, 2, 3, 3, 6], gc=[0.8, 0.8, 0.8, 0.8, 0.5], window=0)
