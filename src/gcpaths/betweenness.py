"""Source-target betweenness of every node (report Section 4.4)."""
from __future__ import annotations

from typing import Optional, Sequence, Union

import numpy as np
import pandas as pd

from . import _validate
from .graph import WindowGraph
from .paths import OptimalPaths, optimal_paths

BETWEENNESS_COLUMNS = ["window", "node", "n_pairs", "count", "betweenness"]


def pairs_per_node(reachable: np.ndarray, sources: np.ndarray, targets: np.ndarray, n_nodes: int) -> np.ndarray:
    """|P_w(v)| of report Eq. 10: reachable source-target pairs in which node v is neither the source nor the target.

    ``reachable`` is the boolean matrix [source, target] of one window.
    """
    reachable = np.asarray(reachable, dtype=bool)
    if reachable.shape != (len(sources), len(targets)):
        raise ValueError("reachable must have shape (len(sources), len(targets))")
    as_source = np.zeros(n_nodes, dtype=np.int64)
    as_target = np.zeros(n_nodes, dtype=np.int64)
    np.add.at(as_source, sources, reachable.sum(axis=1))
    np.add.at(as_target, targets, reachable.sum(axis=0))
    return int(reachable.sum()) - as_source - as_target


def counts_from_fractions(fractions: pd.DataFrame, window: int, n_nodes: int) -> np.ndarray:
    """C_w(v) = sum over pairs (s,t) with v not in {s,t} of f(v; s,t), from an :class:`OptimalPaths` fraction table."""
    x = fractions[(fractions["window"] == window) & (fractions["node"] != fractions["source"])
                  & (fractions["node"] != fractions["target"])]
    return np.bincount(x["node"].to_numpy(), weights=x["fraction"].to_numpy(), minlength=n_nodes)


def betweenness_from_counts(counts: np.ndarray, n_pairs: np.ndarray) -> np.ndarray:
    """B = C / |P(v)| (report Eq. 10); NaN where a node has no pair."""
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n_pairs > 0, counts / n_pairs, np.nan)


def source_target_betweenness(graphs: Union[WindowGraph, Sequence[WindowGraph]], sources: Sequence[int],
                              targets: Sequence[int], length: str = "neg_ln_gc", tol: float = 1e-9,
                              seed: int = 0, paths: Optional[OptimalPaths] = None) -> pd.DataFrame:
    """Fraction of the optimal source-target paths through every node (report Eq. 10).

    B_w(v) = (1/|P_w(v)|) * sum over reachable pairs (s,t) with v not in {s,t} of f_w(v; s,t), where f_w is the
    fraction of the shortest s-t paths that pass through v (all tied paths count equally).

    Parameters
    ----------
    graphs, sources, targets, length, tol, seed
        As in :func:`gcpaths.paths.optimal_paths`, which is called unless ``paths`` is given.
    paths
        Optional precomputed :func:`~gcpaths.paths.optimal_paths` result for the same graphs, endpoints, length and
        tolerance (checked).

    Returns
    -------
    pandas.DataFrame
        Columns ``window, node, n_pairs, count, betweenness``: one row per window and node, then one row per node
        with ``window = -1`` holding the mean of ``betweenness`` over the K windows (NaN for a node without pairs in
        some window) and the sums of ``n_pairs`` and ``count``.
    """
    graphs = _validate.graph_list(graphs)
    n = graphs[0].n_nodes
    S, T = _validate.endpoints(sources, targets, n)
    length = _validate.edge_length(length)
    tol = _validate.tolerance(tol)
    windows = tuple(g.window for g in graphs)
    if paths is None:
        paths = optimal_paths(graphs, S, T, length=length, tol=tol, seed=seed)
    elif (paths.length != length or paths.tol != tol or paths.graph_ids != tuple(g.fingerprint() for g in graphs)
          or not np.array_equal(paths.sources, S) or not np.array_equal(paths.targets, T)):
        raise ValueError("paths was computed for different graphs, endpoints, edge length or tolerance")
    node = np.arange(n)
    per_window, B = [], []
    for w in windows:
        n_pairs = pairs_per_node(paths.reachable(w), S, T, n)
        C = counts_from_fractions(paths.fractions, w, n)
        b = betweenness_from_counts(C, n_pairs)
        B.append(b)
        per_window.append(pd.DataFrame({"window": w, "node": node, "n_pairs": n_pairs, "count": C, "betweenness": b}))
    B = np.vstack(B)
    total_pairs = np.sum([df["n_pairs"].to_numpy() for df in per_window], axis=0)
    total_count = np.sum([df["count"].to_numpy() for df in per_window], axis=0)
    run = pd.DataFrame({"window": -1, "node": node, "n_pairs": total_pairs, "count": total_count,
                        "betweenness": B.mean(axis=0)})
    out = pd.concat(per_window + [run], ignore_index=True)
    return out.astype({"window": np.int64, "node": np.int64, "n_pairs": np.int64})[BETWEENNESS_COLUMNS]
