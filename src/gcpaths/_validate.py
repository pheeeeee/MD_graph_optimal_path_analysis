"""Input checks shared by the analyses."""
from __future__ import annotations

import math
from typing import List, Sequence, Tuple, Union

import numpy as np

from .graph import EDGE_LENGTHS, WindowGraph


def graph_list(graphs: Union[WindowGraph, Sequence[WindowGraph]]) -> List[WindowGraph]:
    """One graph or a sequence of graphs -> list; all on the same nodes, with distinct window indices."""
    if isinstance(graphs, WindowGraph):
        graphs = [graphs]
    graphs = list(graphs)
    if not graphs:
        raise ValueError("need at least one window graph")
    if not all(isinstance(g, WindowGraph) for g in graphs):
        raise TypeError("graphs must be WindowGraph objects")
    if len({g.n_nodes for g in graphs}) != 1:
        raise ValueError("all window graphs must have the same number of nodes")
    windows = [g.window for g in graphs]
    if len(set(windows)) != len(windows):
        raise ValueError(f"window indices must be distinct, got {windows}")
    return graphs


def node_array(nodes: Sequence[int], n_nodes: int, name: str) -> np.ndarray:
    """Non-empty sequence of distinct node indices in 0 .. n_nodes - 1 -> int64 array (order kept)."""
    a = np.asarray(nodes)
    if a.ndim != 1 or a.size == 0:
        raise ValueError(f"{name} must be a non-empty one-dimensional sequence of node indices")
    if not np.issubdtype(a.dtype, np.integer):
        raise TypeError(f"{name} must hold integers, got dtype {a.dtype}")
    a = a.astype(np.int64)
    if (a < 0).any() or (a >= n_nodes).any():
        raise ValueError(f"{name} must lie in 0 .. {n_nodes - 1}")
    if np.unique(a).size != a.size:
        raise ValueError(f"{name} contains a node more than once")
    return a


def endpoints(sources: Sequence[int], targets: Sequence[int], n_nodes: int) -> Tuple[np.ndarray, np.ndarray]:
    """Validated source and target arrays; the two sets must be disjoint."""
    S = node_array(sources, n_nodes, "sources")
    T = node_array(targets, n_nodes, "targets")
    common = np.intersect1d(S, T)
    if common.size:
        raise ValueError(f"sources and targets must be disjoint; shared nodes {common.tolist()}")
    return S, T


def edge_length(length: str) -> str:
    if length not in EDGE_LENGTHS:
        raise ValueError(f"unknown edge length {length!r}; use one of {EDGE_LENGTHS}")
    return length


#: Largest tie tolerance accepted. The tolerance only absorbs floating-point rounding of equal path lengths (about
#: 1e-15 relative); a larger one would merge lengths that really differ, and chains of such merges make "equally
#: short" ambiguous.
MAX_TIE_TOL = 1e-6


def tolerance(tol: float, name: str = "tol", maximum: float = MAX_TIE_TOL) -> float:
    tol = float(tol)
    if not math.isfinite(tol) or tol < 0 or tol > maximum:
        raise ValueError(f"{name} must be a number in [0, {maximum:g}], got {tol}")
    return tol


def seed_value(seed: int) -> int:
    if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)) or seed < 0:
        raise ValueError(f"seed must be a non-negative integer, got {seed!r}")
    return int(seed)
