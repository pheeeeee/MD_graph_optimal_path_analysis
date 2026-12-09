"""Independent checks with NetworkX (optional dependency, ``pip install gcpaths[test]``).

These functions recompute quantities of the analyses by other means, for tests and for validating real runs.
"""
from __future__ import annotations

from typing import Dict, List, Sequence

import numpy as np

from .graph import WindowGraph


def _networkx():
    try:
        import networkx as nx
    except ImportError as err:  # pragma: no cover - depends on the environment
        raise ImportError("gcpaths.checks needs networkx (pip install networkx)") from err
    return nx


def to_networkx(graph: WindowGraph, lengths: np.ndarray):
    """NetworkX graph with every node and edge attribute ``w`` = length."""
    nx = _networkx()
    G = nx.Graph()
    G.add_nodes_from(range(graph.n_nodes))
    G.add_weighted_edges_from(zip(graph.i.tolist(), graph.j.tolist(), np.asarray(lengths, float).tolist()), weight="w")
    return G


def distances(graph: WindowGraph, root: int, length: str = "neg_ln_gc") -> Dict[int, float]:
    """Shortest distances from ``root`` (NetworkX Dijkstra, or breadth-first search for ``length="unit"``)."""
    nx = _networkx()
    G = to_networkx(graph, graph.lengths(length))
    if length == "unit":
        return {k: float(v) for k, v in nx.single_source_shortest_path_length(G, root).items()}
    return dict(nx.single_source_dijkstra_path_length(G, root, weight="w"))


def all_shortest_paths(graph: WindowGraph, s: int, t: int, length: str = "neg_ln_gc") -> List[List[int]]:
    """Every shortest s-t path (NetworkX; for weighted lengths ties must be exact in floating point)."""
    nx = _networkx()
    G = to_networkx(graph, graph.lengths(length))
    weight = None if length == "unit" else "w"
    return [list(p) for p in nx.all_shortest_paths(G, s, t, weight=weight, method="dijkstra")]


def simple_paths_within(graph: WindowGraph, s: int, t: int, lengths: np.ndarray, atol: float) -> List[List[int]]:
    """Brute force: every simple s-t path whose length is within ``atol`` of the shortest (small graphs)."""
    nx = _networkx()
    G = to_networkx(graph, lengths)
    paths = [list(p) for p in nx.all_simple_paths(G, s, t)]
    if not paths:
        return []
    lens = [sum(G[u][v]["w"] for u, v in zip(p[:-1], p[1:])) for p in paths]
    d = min(lens)
    return [p for p, x in zip(paths, lens) if abs(x - d) <= atol]


def subset_betweenness(graph: WindowGraph, sources: Sequence[int], targets: Sequence[int],
                       length: str = "neg_ln_gc") -> np.ndarray:
    """Path counts C(v) from NetworkX ``betweenness_centrality_subset`` (unnormalized; NetworkX halves the value for
    undirected graphs, so it is doubled here)."""
    nx = _networkx()
    G = to_networkx(graph, graph.lengths(length))
    weight = None if length == "unit" else "w"
    bc = nx.betweenness_centrality_subset(G, list(map(int, sources)), list(map(int, targets)), normalized=False,
                                          weight=weight)
    return 2.0 * np.array([bc[v] for v in range(graph.n_nodes)])


def bellman_violation(graph: WindowGraph, d: np.ndarray, lengths: np.ndarray) -> float:
    """Largest violation of |d(u) - d(v)| <= l(u,v) over the edges (inf if an edge joins a reachable and an unreachable
    node). A distance vector with violation <= 0 (up to rounding) and a tight path to every node is optimal."""
    d = np.asarray(d, float)
    lengths = np.asarray(lengths, float)
    di, dj = d[graph.i], d[graph.j]
    if (np.isfinite(di) != np.isfinite(dj)).any():
        return float("inf")
    both = np.isfinite(di) & np.isfinite(dj)
    if not both.any():
        return 0.0
    return float((np.abs(di[both] - dj[both]) - lengths[both]).max())
