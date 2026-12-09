"""Optimal paths between sources and targets (report Sections 4.1-4.3)."""
from __future__ import annotations

import random
import warnings
from dataclasses import dataclass
from typing import List, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from scipy.sparse.csgraph import dijkstra

from . import _validate
from .graph import WindowGraph

PAIR_COLUMNS = ["window", "source", "target", "reachable", "unreachable_reason", "length", "n_steps",
                "n_shortest_paths", "n_dag_nodes", "gc_length", "min_gc", "path"]
FRACTION_COLUMNS = ["window", "source", "target", "node", "dist_from_source", "fraction"]
_INT64_MAX = 2**63 - 1


def tie_tolerance(tol: float, d_st: np.ndarray) -> float:
    """Absolute tie tolerance of one window graph (report Section 4.3): ``tol * max(1, D)``, with D the largest finite
    source-target distance in ``d_st`` (``tol`` if no pair has a path).

    Every comparison of path lengths in the graph uses this one value (counting from a source or from a target, the
    on-path test of Eq. 9, knockouts), so a near-tie is decided the same way wherever it is met.
    """
    d = np.asarray(d_st, dtype=np.float64)
    d = d[np.isfinite(d)]
    return tol * max(1.0, float(d.max())) if d.size else tol


def shortest_path_dag(d: np.ndarray, root: int, u_all: np.ndarray, v_all: np.ndarray, w_all: np.ndarray,
                      atol: float) -> Tuple[List[int], List[int], List[int], List[int]]:
    """Shortest-path DAG from ``root`` and the exact number of shortest paths to every node (report Eq. 8).

    ``d`` holds the shortest distances from ``root``; ``(u_all, v_all, w_all)`` list every edge in both directions
    with its length. An edge ``u -> v`` is tight if ``|d[u] + w - d[v]| <= atol``, the tie tolerance of the graph
    (:func:`tie_tolerance`).

    Returns ``sigma, inn, starts, ends``: ``sigma[v]`` is the number of shortest paths from ``root`` to ``v`` (a
    Python integer, exact; 0 if ``v`` is unreachable), and ``inn[starts[v]:ends[v]]`` are the tight predecessors of
    ``v``. Raises ``ValueError`` if a tight edge does not lead to a strictly larger distance: this happens only for an
    edge that is not longer than the tolerance (gc within about ``atol`` of 1), and equally short paths are then
    undefined.
    """
    n = len(d)
    du, dv = d[u_all], d[v_all]
    fin = np.isfinite(du) & np.isfinite(dv)
    tight = np.zeros(len(u_all), dtype=bool)
    tight[fin] = np.abs(du[fin] + w_all[fin] - dv[fin]) <= atol
    if (du[tight] >= dv[tight]).any():
        raise ValueError(f"an edge is not longer than the tie tolerance ({atol:g}), so equally short paths are "
                         "undefined; is a gc value too close to 1?")
    u, v = u_all[tight], v_all[tight]
    o = np.argsort(v, kind="stable")
    inn, v = u[o].tolist(), v[o]
    starts = np.searchsorted(v, np.arange(n), side="left").tolist()
    ends = np.searchsorted(v, np.arange(n), side="right").tolist()
    reach = np.flatnonzero(np.isfinite(d))
    order = reach[np.argsort(d[reach], kind="stable")].tolist()
    sigma = [0] * n
    sigma[root] = 1
    for x in order:                     # every tight predecessor has a strictly smaller distance (checked above)
        if x != root:
            s = 0
            for p in inn[starts[x]:ends[x]]:
                s += sigma[p]
            sigma[x] = s
    return sigma, inn, starts, ends


def representative_path(s: int, t: int, sigma: List[int], inn: List[int], starts: List[int], ends: List[int],
                        rnd: random.Random) -> List[int]:
    """A shortest s-t path drawn uniformly among all shortest s-t paths.

    Walking back from ``t``, predecessor ``p`` of ``v`` is chosen with probability ``sigma[p] / sigma[v]``, so each
    of the ``sigma[t]`` shortest paths has probability ``1 / sigma[t]``. ``sigma, inn, starts, ends`` come from
    :func:`shortest_path_dag` rooted at ``s``.
    """
    path, v = [t], t
    while v != s:
        r, acc = rnd.randrange(sigma[v]), 0
        for p in inn[starts[v]:ends[v]]:
            acc += sigma[p]
            if r < acc:
                v = p
                break
        else:
            raise RuntimeError(f"path sampling left the shortest-path DAG at node {v}")
        path.append(v)
    return path[::-1]


@dataclass(frozen=True)
class OptimalPaths:
    """Result of :func:`optimal_paths`.

    Attributes
    ----------
    pairs
        One row per window, source and target (sources outer, targets inner, in the given order): ``reachable``,
        ``unreachable_reason`` (empty if reachable), ``length`` = d(s,t), ``n_steps`` of the representative path,
        ``n_shortest_paths`` = sigma(s,t), ``n_dag_nodes`` (nodes on any shortest path), ``gc_length`` (sum of
        -ln gc along the representative path), ``min_gc`` (its weakest edge) and ``path`` (its nodes, s first).
        Unreachable pairs have NaN lengths, ``n_steps = -1``, ``n_shortest_paths = 0`` and an empty path.
    fractions
        One row per window, reachable pair and node on any shortest path: ``dist_from_source`` = d(s,v) and
        ``fraction`` = f(v; s,t) (report Eq. 9).
    graph_ids
        :meth:`~gcpaths.graph.WindowGraph.fingerprint` of every window graph, to match the result to its graphs.
    tie_tol
        Absolute tie tolerance of every window graph (:func:`tie_tolerance`).
    """

    pairs: pd.DataFrame
    fractions: pd.DataFrame
    sources: np.ndarray
    targets: np.ndarray
    n_nodes: int
    windows: Tuple[int, ...]
    length: str
    tol: float
    seed: int
    graph_ids: Tuple[str, ...]
    tie_tol: Tuple[float, ...]

    def reachable(self, window: int) -> np.ndarray:
        """Boolean matrix [source, target] of the pairs with a path in ``window``."""
        p = self.pairs[self.pairs["window"] == window]
        if len(p) != len(self.sources) * len(self.targets):
            raise KeyError(f"window {window} is not in this result")
        a = {int(s): k for k, s in enumerate(self.sources)}
        b = {int(t): k for k, t in enumerate(self.targets)}
        R = np.zeros((len(self.sources), len(self.targets)), dtype=bool)
        for s, t, r in zip(p["source"].to_numpy(), p["target"].to_numpy(), p["reachable"].to_numpy()):
            R[a[int(s)], b[int(t)]] = bool(r)
        return R


def optimal_paths(graphs: Union[WindowGraph, Sequence[WindowGraph]], sources: Sequence[int],
                  targets: Sequence[int], length: str = "neg_ln_gc", tol: float = 1e-9,
                  seed: int = 0) -> OptimalPaths:
    """Shortest paths between every source and every target in every window (report Sections 4.1-4.3).

    Parameters
    ----------
    graphs
        One :class:`WindowGraph` or a sequence of them (one per window, same nodes).
    sources, targets
        Disjoint node indices. Output rows follow their order.
    length
        ``"neg_ln_gc"`` (edge length -ln gc; the optimal path maximizes the product of gc, Eq. 6) or ``"unit"``
        (every edge length 1; the optimal path has the fewest steps, Section 4.2).
    tol
        Tie tolerance tau (at most 1e-6): path lengths in a window graph that differ by at most ``tol * max(1, D)``
        count as equal, D being the largest source-target distance of the graph (Section 4.3, :func:`tie_tolerance`).
    seed
        Seed of the representative path of each pair, drawn uniformly among its shortest paths with
        ``random.Random(f"{seed}:{length}:{window}:{s}:{t}")``.

    Returns
    -------
    OptimalPaths
    """
    graphs = _validate.graph_list(graphs)
    n = graphs[0].n_nodes
    S, T = _validate.endpoints(sources, targets, n)
    length = _validate.edge_length(length)
    tol = _validate.tolerance(tol)
    seed = _validate.seed_value(seed)
    unit = length == "unit"
    pair_rows, frac_rows, tie_tols = [], [], []
    for g in graphs:
        L = g.lengths(length)
        A = g.matrix(L)
        dS = dijkstra(A, directed=False, indices=S)
        dT = dijkstra(A, directed=False, indices=T)
        atol = tie_tolerance(tol, dS[:, T])
        tie_tols.append(atol)
        u_all, v_all, w_all = np.r_[g.i, g.j], np.r_[g.j, g.i], np.r_[L, L]
        dagS = [shortest_path_dag(dS[a], int(S[a]), u_all, v_all, w_all, atol) for a in range(len(S))]
        sigT = [shortest_path_dag(dT[b], int(T[b]), u_all, v_all, w_all, atol)[0] for b in range(len(T))]
        deg = g.degree()
        key = list(zip(g.i.tolist(), g.j.tolist()))
        gc_of = dict(zip(key, g.gc.tolist()))
        nl_of = dict(zip(key, g.lengths("neg_ln_gc").tolist()))
        len_of = dict(zip(key, L.tolist()))
        for a, s in enumerate(S.tolist()):
            sigS, innS, stS, enS = dagS[a]
            for b, t in enumerate(T.tolist()):
                dst = float(dS[a, t])
                base = {"window": g.window, "source": s, "target": t}
                if not np.isfinite(dst):
                    reason = ("source has no edge in this window" if deg[s] == 0 else
                              "target has no edge in this window" if deg[t] == 0 else "different component")
                    pair_rows.append({**base, "reachable": False, "unreachable_reason": reason, "length": np.nan,
                                      "n_steps": -1, "n_shortest_paths": 0, "n_dag_nodes": 0, "gc_length": np.nan,
                                      "min_gc": np.nan, "path": []})
                    continue
                sig = sigS[t]
                if sig < 1 or sig != sigT[b][s]:
                    raise RuntimeError(f"window {g.window}: shortest-path counts of pair ({s}, {t}) differ between "
                                       "its two ends (path lengths within about tol of each other); use a smaller tol")
                on = np.isfinite(dS[a]) & np.isfinite(dT[b])
                on[on] = np.abs(dS[a][on] + dT[b][on] - dst) <= atol
                on_nodes = np.flatnonzero(on).tolist()
                num = {v: sigS[v] * sigT[b][v] for v in on_nodes}
                if max(num.values()) > sig:
                    raise RuntimeError(f"window {g.window}: pair ({s}, {t}) has more shortest paths through a node "
                                       "than in total (path lengths within about tol of each other); use a smaller tol")
                frac = {v: num[v] / sig for v in on_nodes}
                if frac.get(s) != 1.0 or frac.get(t) != 1.0:
                    raise RuntimeError(f"window {g.window}: path fractions of pair ({s}, {t}) miss an endpoint")
                rnd = random.Random(f"{seed}:{length}:{g.window}:{s}:{t}")
                path = representative_path(s, t, sigS, innS, stS, enS, rnd)
                steps = [(min(x, y), max(x, y)) for x, y in zip(path[:-1], path[1:])]
                if (path[0] != s or path[-1] != t or len(set(path)) != len(path)
                        or any(e not in gc_of for e in steps)):
                    raise RuntimeError(f"window {g.window}: invalid representative path for pair ({s}, {t})")
                plen = float(len(steps)) if unit else float(sum(len_of[e] for e in steps))
                if abs(plen - dst) > atol:
                    raise RuntimeError(f"window {g.window}: representative path of ({s}, {t}) is not shortest")
                gcs = [gc_of[e] for e in steps]
                pair_rows.append({**base, "reachable": True, "unreachable_reason": "", "length": dst,
                                  "n_steps": len(steps), "n_shortest_paths": sig, "n_dag_nodes": len(on_nodes),
                                  "gc_length": float(sum(nl_of[e] for e in steps)), "min_gc": float(min(gcs)),
                                  "path": path})
                frac_rows.extend((g.window, s, t, v, float(dS[a][v]), frac[v]) for v in on_nodes)
    pairs = pd.DataFrame(pair_rows, columns=PAIR_COLUMNS)
    if int(pairs["n_shortest_paths"].max()) <= _INT64_MAX:
        pairs["n_shortest_paths"] = pairs["n_shortest_paths"].astype(np.int64)
    else:
        warnings.warn("some shortest-path counts exceed int64; column n_shortest_paths kept as Python integers")
    pairs = pairs.astype({"window": np.int64, "source": np.int64, "target": np.int64, "reachable": bool,
                          "n_steps": np.int64, "n_dag_nodes": np.int64})
    fractions = pd.DataFrame(frac_rows, columns=FRACTION_COLUMNS).astype(
        {"window": np.int64, "source": np.int64, "target": np.int64, "node": np.int64,
         "dist_from_source": np.float64, "fraction": np.float64})
    return OptimalPaths(pairs=pairs, fractions=fractions, sources=S, targets=T, n_nodes=n,
                        windows=tuple(g.window for g in graphs), length=length, tol=tol, seed=seed,
                        graph_ids=tuple(g.fingerprint() for g in graphs), tie_tol=tuple(tie_tols))
