"""Router knockout: how much longer do optimal paths get without a node (report Section 4.8)."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from scipy.sparse.csgraph import dijkstra

from . import _validate
from .graph import WindowGraph
from .paths import tie_tolerance

WINDOW_COLUMNS = ["window", "node", "group", "n_pairs", "n_increased", "n_disconnected", "mean_delta", "max_delta"]
RUN_COLUMNS = ["node", "group", "mean_delta", "n_windows_delta", "mean_disconnected", "n_disconnected",
               "n_windows_on_path", "n_windows"]
PAIR_COLUMNS = ["window", "node", "source", "target", "delta", "disconnected"]
ALL = "all"


@dataclass(frozen=True)
class KnockoutResult:
    """Result of :func:`router_knockout`.

    Attributes
    ----------
    windows
        One row per window, removed node and target group (each group and ``"all"``): ``n_pairs`` = pairs of the
        group that keep a path, ``n_increased`` = pairs whose distance grows, ``n_disconnected`` = pairs that lose
        every path (report Eq. 18), ``mean_delta`` (Eq. 19; NaN when no pair of the group keeps a path) and
        ``max_delta``. Only nodes on at least one optimal path of the window appear.
    run
        One row per node (on an optimal path in some window) and group; run values are means over the K windows,
        where a window in which the node lies on no optimal path has Delta = 0 and no lost pair. ``mean_delta`` =
        mean of the window values of ``mean_delta``, leaving out windows in which no pair of the group keeps a path
        (the group has no pair with a path, or the node disconnects all of them); ``n_windows_delta`` = windows in
        that mean; ``mean_disconnected`` = mean of ``n_disconnected`` over the K windows and ``n_disconnected`` =
        its sum; ``n_windows_on_path``; ``n_windows`` = K.
    pairs
        With ``keep_pairs=True``: one row per window, removed node and reachable pair: ``delta`` (NaN if
        disconnected) and ``disconnected``.
    """

    windows: pd.DataFrame
    run: pd.DataFrame
    pairs: Optional[pd.DataFrame]
    sources: np.ndarray
    targets: np.ndarray
    groups: Tuple[str, ...]
    length: str
    tol: float


def path_nodes(dS: np.ndarray, dT: np.ndarray, d: np.ndarray, atol: float) -> np.ndarray:
    """Boolean [node]: lies on at least one shortest path of a reachable source-target pair.

    ``dS[a, v]`` and ``dT[b, v]`` are distances from source a and target b; ``d[a, b] = dS[a, targets[b]]``.
    Node v lies on a shortest a-b path iff ``|dS[a, v] + dT[b, v] - d[a, b]| <= atol``, the tie tolerance of the
    graph (:func:`gcpaths.paths.tie_tolerance`).
    """
    reach = np.isfinite(d)
    total = dS[:, None, :] + dT[None, :, :]
    with np.errstate(invalid="ignore"):
        on = np.isfinite(total) & (np.abs(total - d[:, :, None]) <= atol)
    on &= reach[:, :, None]
    return on.any(axis=(0, 1))


def router_knockout(graphs: Union[WindowGraph, Sequence[WindowGraph]], sources: Sequence[int],
                    targets: Sequence[int], target_groups: Optional[Sequence[str]] = None,
                    length: str = "neg_ln_gc", tol: float = 1e-9, keep_pairs: bool = False) -> KnockoutResult:
    """Remove each node on an optimal path, one at a time, and measure how much the paths lengthen (Section 4.8).

    For node x (not a source or target) and reachable pair (s,t): Delta(x; s,t) = d^(-x)(s,t) - d(s,t) >= 0
    (report Eq. 17), where d^(-x) is the distance without x and its edges; Delta within the tie tolerance of the
    window graph (:func:`gcpaths.paths.tie_tolerance`) of 0 is set to 0, so Delta > 0 exactly when every shortest s-t
    path passes through x. Pairs that lose every path are
    counted as disconnected (Eq. 18). Only nodes on at least one shortest path of a window can change a distance, so
    only they are removed in that window.

    Parameters
    ----------
    graphs, sources, targets, length, tol
        As in :func:`gcpaths.paths.optimal_paths`.
    target_groups
        Optional label of every target (e.g. its CD3 subunit), aligned with ``targets``; results are given per group
        and for all targets (group ``"all"``).
    keep_pairs
        Also return the per-pair values.
    """
    graphs = _validate.graph_list(graphs)
    n = graphs[0].n_nodes
    S, T = _validate.endpoints(sources, targets, n)
    length = _validate.edge_length(length)
    tol = _validate.tolerance(tol)
    if target_groups is None:
        labels = np.array([ALL] * len(T), dtype=object)
        groups = (ALL,)
    else:
        labels = np.asarray([str(x) for x in target_groups], dtype=object)
        if labels.shape != (len(T),):
            raise ValueError("target_groups needs one label per target")
        if ALL in set(labels):
            raise ValueError(f"'{ALL}' is reserved for the group of all targets")
        groups = tuple(dict.fromkeys(labels.tolist())) + (ALL,)
    columns = {grp: (np.ones(len(T), dtype=bool) if grp == ALL else labels == grp) for grp in groups}
    endpoint = np.zeros(n, dtype=bool)
    endpoint[S] = True
    endpoint[T] = True
    win_rows, pair_rows, baseline, on_path, found = [], [], {}, {}, {}
    for g in graphs:
        L = g.lengths(length)
        A = g.matrix(L)
        dS = dijkstra(A, directed=False, indices=S)
        dT = dijkstra(A, directed=False, indices=T)
        d0 = dS[:, T]
        reach = np.isfinite(d0)
        baseline[g.window] = {grp: int(reach[:, cols].sum()) for grp, cols in columns.items()}
        atol = tie_tolerance(tol, d0)
        X = np.flatnonzero(path_nodes(dS, dT, d0, atol) & ~endpoint)
        on_path[g.window] = set(X.tolist())
        for x in X.tolist():
            keep = (g.i != x) & (g.j != x)
            dx = dijkstra(g.matrix(L, keep=keep), directed=False, indices=S)[:, T]
            ok = reach & np.isfinite(dx)
            disc = reach & ~np.isfinite(dx)
            delta = np.where(ok, dx - d0, np.nan)
            small = ok & (np.abs(delta) <= atol)
            delta[small] = 0.0
            if (delta[ok] < 0).any():
                raise RuntimeError(f"window {g.window}: removing node {x} shortened a path")
            for grp, cols in columns.items():
                vals = delta[:, cols][ok[:, cols]]
                row = {"window": g.window, "node": x, "group": grp, "n_pairs": int(vals.size),
                       "n_increased": int((vals > 0).sum()), "n_disconnected": int(disc[:, cols].sum()),
                       "mean_delta": float(vals.mean()) if vals.size else np.nan,
                       "max_delta": float(vals.max()) if vals.size else np.nan}
                win_rows.append(row)
                found[(g.window, x, grp)] = (row["mean_delta"], row["n_disconnected"])
            if keep_pairs:
                a_idx, b_idx = np.nonzero(reach)
                pair_rows.extend({"window": g.window, "node": x, "source": int(S[a]), "target": int(T[b]),
                                  "delta": float(delta[a, b]), "disconnected": bool(disc[a, b])}
                                 for a, b in zip(a_idx.tolist(), b_idx.tolist()))
    windows = pd.DataFrame(win_rows, columns=WINDOW_COLUMNS)
    run_rows = []
    for x in sorted(set().union(*on_path.values())):
        for grp in groups:
            means, disc = [], []
            for g in graphs:
                if x in on_path[g.window]:
                    mean_delta, disc_w = found[(g.window, x, grp)]
                else:                       # x on no shortest path: no distance changes, no pair is lost
                    mean_delta, disc_w = (0.0 if baseline[g.window][grp] > 0 else np.nan), 0
                means.append(mean_delta)
                disc.append(disc_w)
            means = np.array(means)
            defined = np.isfinite(means)
            run_rows.append({"node": x, "group": grp,
                             "mean_delta": float(means[defined].mean()) if defined.any() else np.nan,
                             "n_windows_delta": int(defined.sum()),
                             "mean_disconnected": float(np.mean(disc)),
                             "n_disconnected": int(np.sum(disc)),
                             "n_windows_on_path": sum(x in on_path[g.window] for g in graphs),
                             "n_windows": len(graphs)})
    run = pd.DataFrame(run_rows, columns=RUN_COLUMNS)
    pairs = pd.DataFrame(pair_rows, columns=PAIR_COLUMNS) if keep_pairs else None
    return KnockoutResult(windows=windows, run=run, pairs=pairs, sources=S, targets=T, groups=groups,
                          length=length, tol=tol)
