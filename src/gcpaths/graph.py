"""Residue graphs of one time window and the edge lengths used to find paths."""
from __future__ import annotations

import hashlib
from dataclasses import dataclass
from typing import List, Sequence

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

#: Edge lengths understood by the analyses: ``"neg_ln_gc"`` is l = -ln(gc), ``"unit"`` is l = 1 for every edge.
EDGE_LENGTHS = ("neg_ln_gc", "unit")

#: Columns required in an edge table (see :func:`graphs_from_edges`).
EDGE_COLUMNS = ("window", "node_i", "node_j", "gc")


@dataclass(frozen=True, eq=False)
class WindowGraph:
    """Undirected residue graph of one time window.

    Nodes are the integers ``0 .. n_nodes - 1``. Edge ``e`` joins ``i[e] < j[e]`` and carries a generalized
    correlation ``gc[e]`` with ``0 < gc[e] < 1``; no pair of nodes is joined twice. The arrays are copied and made
    read-only. The order of the edges is kept: it never changes a distance, a path count or a path fraction, only
    which of several equally short paths is drawn as the representative path.

    Parameters
    ----------
    n_nodes
        Number of nodes.
    i, j
        Integer end points of every edge, ``0 <= i < j < n_nodes``.
    gc
        Generalized correlation of every edge, ``0 < gc < 1``.
    window
        Non-negative window index; it appears in output tables and in random seeds.
    """

    n_nodes: int
    i: np.ndarray
    j: np.ndarray
    gc: np.ndarray
    window: int = 0

    def __post_init__(self):
        if isinstance(self.n_nodes, bool) or not isinstance(self.n_nodes, (int, np.integer)) or self.n_nodes < 1:
            raise ValueError(f"n_nodes must be a positive integer, got {self.n_nodes!r}")
        if isinstance(self.window, bool) or not isinstance(self.window, (int, np.integer)) or self.window < 0:
            raise ValueError(f"window must be a non-negative integer, got {self.window!r}")
        n = int(self.n_nodes)
        i_in, j_in, gc_in = np.asarray(self.i), np.asarray(self.j), np.asarray(self.gc)
        for name, a in (("i", i_in), ("j", j_in)):
            if a.ndim != 1:
                raise ValueError(f"{name} must be one-dimensional")
            if a.size and not np.issubdtype(a.dtype, np.integer):
                raise TypeError(f"{name} must hold integers, got dtype {a.dtype}")
        if gc_in.ndim != 1:
            raise ValueError("gc must be one-dimensional")
        if not (i_in.size == j_in.size == gc_in.size):
            raise ValueError(f"i, j and gc differ in length ({i_in.size}, {j_in.size}, {gc_in.size})")
        i = np.array(i_in, dtype=np.int64)
        j = np.array(j_in, dtype=np.int64)
        gc = np.array(gc_in, dtype=np.float64)
        if i.size:
            if (i < 0).any() or (j >= n).any() or (i >= j).any():
                raise ValueError(f"every edge needs 0 <= i < j < n_nodes = {n}")
            if np.unique(i * n + j).size != i.size:
                raise ValueError("an edge appears more than once")
            if not np.isfinite(gc).all() or (gc <= 0).any() or (gc >= 1).any():
                raise ValueError("every gc must satisfy 0 < gc < 1")
        for a in (i, j, gc):
            a.setflags(write=False)
        object.__setattr__(self, "n_nodes", n)
        object.__setattr__(self, "window", int(self.window))
        object.__setattr__(self, "i", i)
        object.__setattr__(self, "j", j)
        object.__setattr__(self, "gc", gc)

    @property
    def n_edges(self) -> int:
        """Number of edges."""
        return int(self.i.size)

    def lengths(self, kind: str = "neg_ln_gc") -> np.ndarray:
        """Edge lengths: ``-ln(gc)`` for ``kind="neg_ln_gc"``, 1 for ``kind="unit"`` (report Eqs. 4 and 6)."""
        if kind == "neg_ln_gc":
            return -np.log(self.gc)
        if kind == "unit":
            return np.ones(self.n_edges)
        raise ValueError(f"unknown edge length {kind!r}; use one of {EDGE_LENGTHS}")

    def matrix(self, lengths: np.ndarray, keep: np.ndarray = None) -> csr_matrix:
        """Symmetric sparse length matrix for :func:`scipy.sparse.csgraph.dijkstra`.

        ``lengths`` gives one positive, finite length per edge. ``keep`` (boolean, one per edge) drops the edges
        that are False, e.g. the edges of a removed node.
        """
        lengths = np.asarray(lengths, dtype=np.float64)
        if lengths.shape != (self.n_edges,):
            raise ValueError(f"need one length per edge ({self.n_edges}), got shape {lengths.shape}")
        if not np.isfinite(lengths).all() or (lengths <= 0).any():
            raise ValueError("edge lengths must be positive and finite")
        i, j = self.i, self.j
        if keep is not None:
            keep = np.asarray(keep, dtype=bool)
            if keep.shape != (self.n_edges,):
                raise ValueError("keep needs one boolean per edge")
            i, j, lengths = i[keep], j[keep], lengths[keep]
        return csr_matrix((np.r_[lengths, lengths], (np.r_[i, j], np.r_[j, i])), shape=(self.n_nodes, self.n_nodes))

    def degree(self) -> np.ndarray:
        """Number of edges of every node."""
        return np.bincount(np.r_[self.i, self.j], minlength=self.n_nodes)

    def fingerprint(self) -> str:
        """SHA-256 of the graph: number of nodes, window, and every edge with its gc, in order."""
        h = hashlib.sha256(np.array([self.n_nodes, self.window], dtype=np.int64).tobytes())
        for a in (self.i, self.j, self.gc):
            h.update(a.tobytes())
        return h.hexdigest()


def graphs_from_edges(edges: pd.DataFrame, n_nodes: int) -> List[WindowGraph]:
    """Split an edge table into one :class:`WindowGraph` per window.

    ``edges`` needs the columns ``window``, ``node_i``, ``node_j`` and ``gc`` (one row per edge and window).
    Windows are returned in increasing order; within a window the row order of the table is kept.
    """
    missing = [c for c in EDGE_COLUMNS if c not in edges.columns]
    if missing:
        raise ValueError(f"edge table lacks columns {missing}")
    if len(edges) == 0:
        raise ValueError("edge table is empty")
    win = edges["window"].to_numpy()
    if not np.issubdtype(win.dtype, np.integer):
        raise TypeError(f"column 'window' must hold integers, got dtype {win.dtype}")
    graphs = []
    for w in np.unique(win):
        e = edges[win == w]
        graphs.append(WindowGraph(n_nodes=n_nodes, i=e["node_i"].to_numpy(), j=e["node_j"].to_numpy(),
                                  gc=e["gc"].to_numpy(), window=int(w)))
    return graphs


def edge_classes_by_part(graph: WindowGraph, part: Sequence) -> np.ndarray:
    """Class of every edge for the stratified shuffle (report Eq. 15).

    ``part`` gives the part of every node (for example ``"TCR"``, ``"pMHC"``, ``"CD3"``); no node may lack one. An
    edge is ``"inter"`` when its two nodes lie in different parts and ``"intra"`` otherwise.
    """
    part = np.asarray(part, dtype=object)
    if part.shape != (graph.n_nodes,):
        raise ValueError(f"need one part per node ({graph.n_nodes}), got shape {part.shape}")
    missing = np.flatnonzero(pd.isna(part) | (part == ""))
    if missing.size:
        raise ValueError(f"part is missing for {missing.size} node(s), e.g. nodes {missing[:10].tolist()}")
    return np.where(part[graph.i] != part[graph.j], "inter", "intra")
