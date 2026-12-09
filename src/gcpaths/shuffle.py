"""Shuffle tests: which nodes carry optimal paths because of the correlation pattern (report Sections 4.5-4.7)."""
from __future__ import annotations

import zlib
from dataclasses import dataclass
from typing import Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from scipy.sparse.csgraph import dijkstra

from . import _validate
from .betweenness import betweenness_from_counts, pairs_per_node
from .graph import WindowGraph
from .paths import shortest_path_dag, tie_tolerance
from .stats import length_summary, null_summary

RESIDUE_COLUMNS = ["window", "node", "n_pairs", "B_obs", "B_null_mean", "B_null_sd", "z", "p_high", "p_low"]
PAIR_COLUMNS = ["window", "source", "target", "reachable", "d_obs", "d_null_mean", "d_null_sd", "d_null_median", "z",
                "p_shorter", "p_longer"]


def permutation(n_edges: int, seed: int, key: str, window: int, shuffle: int,
                classes: Optional[np.ndarray] = None) -> np.ndarray:
    """Edge permutation of one window and shuffle (report Eqs. 11 and 16).

    The generator is ``numpy.random.Generator(PCG64(SeedSequence([seed, crc32(key), window, shuffle])))``. Without
    ``classes`` the result is ``generator.permutation(n_edges)``. With ``classes`` (one label per edge) each class is
    permuted within itself, classes taken in sorted order, each with ``generator.permutation`` of its size; so
    ``classes[perm] == classes``. The shuffled lengths are ``lengths[perm]``.
    """
    ss = np.random.SeedSequence([seed, zlib.crc32(key.encode()), window, shuffle])
    rng = np.random.Generator(np.random.PCG64(ss))
    if classes is None:
        return rng.permutation(n_edges)
    classes = np.asarray(classes)
    if classes.shape != (n_edges,):
        raise ValueError(f"need one class per edge ({n_edges}), got shape {classes.shape}")
    perm = np.empty(n_edges, dtype=np.int64)
    for c in sorted(set(classes.tolist())):
        idx = np.flatnonzero(classes == c)
        perm[idx] = idx[rng.permutation(idx.size)]
    return perm


def _unique_trees(dS: np.ndarray, S: np.ndarray, U: np.ndarray, V: np.ndarray, Wd: np.ndarray, atol: float) -> bool:
    """True if every reachable non-root node has exactly one tight predecessor in every source's tree, i.e. every
    shortest path from a source is unique (and is the Dijkstra predecessor path). ``atol``: tie tolerance of the
    graph."""
    du, dv = dS[:, U], dS[:, V]
    fin = np.isfinite(du) & np.isfinite(dv)
    w = np.broadcast_to(Wd, du.shape)
    tight = np.zeros(du.shape, dtype=bool)
    tight[fin] = np.abs(du[fin] + w[fin] - dv[fin]) <= atol
    if (du[tight] >= dv[tight]).any():
        raise ValueError(f"an edge is not longer than the tie tolerance ({atol:g}), so equally short paths are "
                         "undefined; is a gc value too close to 1?")
    rows, cols = np.nonzero(tight)
    counts = np.zeros(dS.shape, dtype=np.int64)
    np.add.at(counts, (rows, V[cols]), 1)
    reach = np.isfinite(dS)
    reach[np.arange(len(S)), S] = False
    return bool((counts[reach] == 1).all())


def _tree_counts(dS: np.ndarray, pred: np.ndarray, S: np.ndarray, T: np.ndarray, n: int) -> np.ndarray:
    """Path counts C(v) along unique shortest paths: walk each Dijkstra predecessor path, endpoints excluded."""
    C = np.zeros(n)
    for a, s in enumerate(S.tolist()):
        pr = pred[a].tolist()
        for t in T.tolist():
            if not np.isfinite(dS[a, t]):
                continue
            v = pr[t]
            while v != s:
                C[v] += 1.0
                v = pr[v]
    return C


def _exact_counts(A, dS: np.ndarray, S: np.ndarray, T: np.ndarray, U: np.ndarray, V: np.ndarray, Wd: np.ndarray,
                  atol: float, n: int) -> np.ndarray:
    """C(v) = sum over reachable pairs, v not in {s,t}, of sigma(s,v) sigma(v,t) / sigma(s,t) (exact counts);
    ``atol``: tie tolerance of the graph."""
    dT = dijkstra(A, directed=False, indices=T)
    sig_s = [shortest_path_dag(dS[a], int(S[a]), U, V, Wd, atol)[0] for a in range(len(S))]
    sig_t = [shortest_path_dag(dT[b], int(T[b]), U, V, Wd, atol)[0] for b in range(len(T))]
    C = np.zeros(n)
    for a, s in enumerate(S.tolist()):
        for b, t in enumerate(T.tolist()):
            dst = dS[a, t]
            if not np.isfinite(dst):
                continue
            sig = sig_s[a][t]
            if sig < 1 or sig != sig_t[b][s]:
                raise RuntimeError(f"shortest-path counts of pair ({s}, {t}) differ between its two ends (path lengths "
                                   "within about tol of each other); use a smaller tol")
            on = np.isfinite(dS[a]) & np.isfinite(dT[b])
            on[on] = np.abs(dS[a][on] + dT[b][on] - dst) <= atol
            for v in np.flatnonzero(on).tolist():
                num = sig_s[a][v] * sig_t[b][v]
                if num > sig:
                    raise RuntimeError(f"pair ({s}, {t}) has more shortest paths through node {v} than in total (path "
                                       "lengths within about tol of each other); use a smaller tol")
                if v != s and v != t:
                    C[v] += num / sig
    return C


def window_counts(graph: WindowGraph, lengths: np.ndarray, S: np.ndarray, T: np.ndarray, tol: float,
                  exact: bool = False) -> Tuple[np.ndarray, np.ndarray, bool]:
    """Distances d(s,t) [source, target] and path counts C(v) for one window with the given edge lengths.

    ``tol`` is the relative tie tolerance; the graph uses its own ``tol * max(1, D)``
    (:func:`gcpaths.paths.tie_tolerance`), as :func:`gcpaths.paths.optimal_paths` does. Uses the unique-path tree walk
    when every shortest path from a source is unique, otherwise (or with ``exact=True``) exact counting on the
    shortest-path DAG. Returns ``(d, C, used_tree_walk)``.
    """
    A = graph.matrix(lengths)
    U, V, Wd = np.r_[graph.i, graph.j], np.r_[graph.j, graph.i], np.r_[lengths, lengths]
    dS, pred = dijkstra(A, directed=False, indices=S, return_predecessors=True)
    atol = tie_tolerance(tol, dS[:, T])
    if not exact and _unique_trees(dS, S, U, V, Wd, atol):
        return dS[:, T], _tree_counts(dS, pred, S, T, graph.n_nodes), True
    return dS[:, T], _exact_counts(A, dS, S, T, U, V, Wd, atol, graph.n_nodes), False


@dataclass(frozen=True)
class ShuffleResult:
    """Result of :func:`shuffle_test`.

    Attributes
    ----------
    residues
        ``window, node, n_pairs, B_obs, B_null_mean, B_null_sd, z, p_high, p_low``: one row per window and node, then
        ``window = -1`` rows for the mean over windows (null value m of the mean = mean of shuffle m over windows;
        NaN for a node without pairs in some window).
    pairs
        ``window, source, target, reachable, d_obs, d_null_mean, d_null_sd, d_null_median, z, p_shorter, p_longer``.
    C_obs, C_null, D_obs, D_null, n_pairs
        Arrays ``[window, node]``, ``[window, shuffle, node]``, ``[window, source, target]``,
        ``[window, shuffle, source, target]``, ``[window, node]``: path counts, distances, and |P_w(v)|.
    n_exact
        Window-shuffles counted exactly because of ties (the others used the unique-path tree walk; the observed graphs
        are always counted exactly).
    """

    residues: pd.DataFrame
    pairs: pd.DataFrame
    C_obs: np.ndarray
    C_null: np.ndarray
    D_obs: np.ndarray
    D_null: np.ndarray
    n_pairs: np.ndarray
    sources: np.ndarray
    targets: np.ndarray
    windows: Tuple[int, ...]
    n_shuffles: int
    seed: int
    key: str
    stratified: bool
    n_exact: int
    tol: float
    eps: float


def shuffle_test(graphs: Union[WindowGraph, Sequence[WindowGraph]], sources: Sequence[int], targets: Sequence[int],
                 n_shuffles: int = 1000, seed: int = 0, *, key: str,
                 edge_classes: Optional[Sequence[np.ndarray]] = None, tol: float = 1e-9, eps: float = 1e-12,
                 check_exact: int = 0) -> ShuffleResult:
    """Compare optimal paths on the GC-weighted graph with graphs whose edge lengths are shuffled (Sections 4.5-4.7).

    In every window, the edge lengths l = -ln(gc) are permuted over the window's edges (``edge_classes=None``: plain
    shuffle, Eq. 11) or within each class of edges (``edge_classes``: one label array per window, aligned with the
    window's edges, e.g. from :func:`gcpaths.graph.edge_classes_by_part`; stratified shuffle, Eqs. 15-16). The
    contacts are unchanged. For the observed and every shuffled graph, the source-target betweenness (Eq. 10) and
    the distance of every pair are computed; the observed values are compared with the shuffles by
    :func:`gcpaths.stats.null_summary` (Eqs. 12-13) and :func:`gcpaths.stats.length_summary` (Eq. 14).

    Parameters
    ----------
    graphs, sources, targets
        As in :func:`gcpaths.paths.optimal_paths`.
    n_shuffles
        Number of shuffles M (>= 2).
    seed, key
        Shuffle m of window w uses ``SeedSequence([seed, crc32(key), w, m])`` (see :func:`permutation`). ``key``
        (required, keyword only) names the run, e.g. its input name, so that every run is shuffled with its own
        random numbers (report Section 4.5).
    edge_classes
        ``None`` or one class-label array per window for the stratified shuffle.
    tol
        Tie tolerance tau: every graph, observed or shuffled, uses its own ``tol * max(1, D)``
        (:func:`gcpaths.paths.tie_tolerance`); shuffled path lengths are compared with the observed ones within the
        observed graph's tolerance.
    eps
        Betweenness values within ``eps`` count as equal in the p-values.
    check_exact
        Recount the first ``check_exact`` shuffles of every window exactly and require the same counts.
    """
    graphs = _validate.graph_list(graphs)
    n = graphs[0].n_nodes
    S, T = _validate.endpoints(sources, targets, n)
    tol = _validate.tolerance(tol)
    eps = _validate.tolerance(eps, "eps", maximum=np.inf)
    seed = _validate.seed_value(seed)
    if isinstance(n_shuffles, bool) or not isinstance(n_shuffles, (int, np.integer)) or n_shuffles < 2:
        raise ValueError(f"n_shuffles must be an integer >= 2, got {n_shuffles!r}")
    n_shuffles = int(n_shuffles)
    if not isinstance(key, str):
        raise TypeError("key must be a string")
    if not key:
        raise ValueError("key must name the run (an empty key is not allowed)")
    if edge_classes is not None:
        edge_classes = [np.asarray(c) for c in edge_classes]
        if len(edge_classes) != len(graphs):
            raise ValueError("edge_classes needs one array per window")
        for g, c in zip(graphs, edge_classes):
            if c.shape != (g.n_edges,):
                raise ValueError(f"window {g.window}: need one edge class per edge ({g.n_edges})")
    K = len(graphs)
    C_obs = np.zeros((K, n))
    C_null = np.zeros((K, n_shuffles, n))
    D_obs = np.full((K, len(S), len(T)), np.inf)
    D_null = np.full((K, n_shuffles, len(S), len(T)), np.inf)
    n_pairs = np.zeros((K, n), dtype=np.int64)
    n_exact = 0
    for k, g in enumerate(graphs):
        L = g.lengths("neg_ln_gc")
        classes = None if edge_classes is None else edge_classes[k]
        d_o, c_o, _ = window_counts(g, L, S, T, tol, exact=True)     # same counting and checks as optimal_paths
        D_obs[k], C_obs[k] = d_o, c_o
        reach = np.isfinite(d_o)
        n_pairs[k] = pairs_per_node(reach, S, T, n)
        identity = np.arange(g.n_edges)
        for m in range(n_shuffles):
            perm = permutation(g.n_edges, seed, key, g.window, m, classes)
            if not np.array_equal(np.sort(perm), identity) or (classes is not None
                                                                and not np.array_equal(classes[perm], classes)):
                raise RuntimeError(f"window {g.window}, shuffle {m}: not a valid (class-preserving) permutation")
            Lm = L[perm]
            d_m, c_m, tree = window_counts(g, Lm, S, T, tol)
            n_exact += not tree
            if not np.array_equal(np.isfinite(d_m), reach):
                raise RuntimeError(f"window {g.window}, shuffle {m}: reachability changed although contacts did not")
            if m < check_exact:
                c_x = window_counts(g, Lm, S, T, tol, exact=True)[1]
                if np.abs(c_x - c_m).max() > 1e-9:
                    raise RuntimeError(f"window {g.window}, shuffle {m}: tree-walk counts differ from exact counts")
            D_null[k, m], C_null[k, m] = d_m, c_m
    B_obs = betweenness_from_counts(C_obs, n_pairs)
    B_null = betweenness_from_counts(C_null, n_pairs[:, None, :])
    node = np.arange(n)
    frames = []
    for k in list(range(K)) + [-1]:
        if k >= 0:
            obs, null, npair, w = B_obs[k], B_null[k], n_pairs[k], graphs[k].window
        else:
            obs, null, npair, w = B_obs.mean(axis=0), B_null.mean(axis=0), n_pairs.sum(axis=0), -1
        m_, sd, z, ph, pl = null_summary(obs, null, eps)
        frames.append(pd.DataFrame({"window": w, "node": node, "n_pairs": npair, "B_obs": obs, "B_null_mean": m_,
                                    "B_null_sd": sd, "z": z, "p_high": ph, "p_low": pl}))
    residues = pd.concat(frames, ignore_index=True).astype({"window": np.int64, "node": np.int64,
                                                             "n_pairs": np.int64})[RESIDUE_COLUMNS]
    pair_frames = []
    ss, tt = np.meshgrid(S, T, indexing="ij")
    for k, g in enumerate(graphs):
        m_, sd, med, z, p_sh, p_lo = length_summary(D_obs[k], D_null[k], tie_tolerance(tol, D_obs[k]))
        fin = np.isfinite(D_obs[k])
        pair_frames.append(pd.DataFrame({
            "window": g.window, "source": ss.ravel(), "target": tt.ravel(), "reachable": fin.ravel(),
            "d_obs": np.where(fin, D_obs[k], np.nan).ravel(), "d_null_mean": m_.ravel(), "d_null_sd": sd.ravel(),
            "d_null_median": med.ravel(), "z": z.ravel(), "p_shorter": p_sh.ravel(), "p_longer": p_lo.ravel()}))
    pairs = pd.concat(pair_frames, ignore_index=True).astype({"window": np.int64, "source": np.int64,
                                                              "target": np.int64})[PAIR_COLUMNS]
    return ShuffleResult(residues=residues, pairs=pairs, C_obs=C_obs, C_null=C_null, D_obs=D_obs, D_null=D_null,
                         n_pairs=n_pairs, sources=S, targets=T, windows=tuple(g.window for g in graphs),
                         n_shuffles=n_shuffles, seed=seed, key=key, stratified=edge_classes is not None,
                         n_exact=n_exact, tol=tol, eps=eps)
