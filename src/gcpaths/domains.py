"""Domain-level routes of optimal paths (report Section 4.9)."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from scipy.sparse.csgraph import dijkstra

from . import _validate
from .graph import WindowGraph
from .paths import OptimalPaths, optimal_paths, shortest_path_dag, tie_tolerance

ALL = "all"


def merge_route(labels: Sequence[str]) -> Tuple[str, ...]:
    """Domain sequence of a path with consecutive repeats merged (report Eq. 20); a domain can recur later."""
    out: List[str] = []
    for x in labels:
        if not out or out[-1] != x:
            out.append(x)
    return tuple(out)


@dataclass(frozen=True)
class DomainRoutes:
    """Result of :func:`domain_routes`.

    Attributes
    ----------
    routes
        One row per window and reachable pair: ``group`` (of the target), ``route`` (domains joined by ``sep``,
        from the representative path) and ``n_domains``.
    route_shares
        ``window, group, route, n_pairs, share``: share of the reachable pairs of the group taking the route
        (report Eq. 21); ``window = -1`` rows hold the mean share over windows (a route absent in a window counts 0;
        windows without a pair of the group are left out).
    occupancy
        ``window, source, target, group, domain, occupancy``: U(D; s,t), the sum of f(v; s,t) over the nodes of
        domain D (report Eq. 22), for every domain on a shortest path of the pair.
    occupancy_mean
        ``window, group, domain, n_pairs, mean_occupancy``: mean of U over the reachable pairs of the group (domains
        absent from a pair count 0); ``window = -1`` rows hold the mean over windows (as for ``route_shares``).
    entry, entry_mean
        With ``module_of``: ``window, source, target, group, module, share`` = Q(module; s,t) (report Eq. 23), and
        ``window, group, module, n_pairs, mean_share``, its mean over the reachable pairs of the group
        (``window = -1``: mean over windows, as for ``route_shares``).
    """

    routes: pd.DataFrame
    route_shares: pd.DataFrame
    occupancy: pd.DataFrame
    occupancy_mean: pd.DataFrame
    entry: Optional[pd.DataFrame]
    entry_mean: Optional[pd.DataFrame]


def _labels(values: Sequence, n: int, name: str, allow_empty: bool) -> np.ndarray:
    arr = np.empty(n, dtype=object)
    values = list(values)
    if len(values) != n:
        raise ValueError(f"{name} needs one entry per node ({n}), got {len(values)}")
    for k, x in enumerate(values):
        if x is None or (not isinstance(x, str) and bool(pd.isna(x))) or str(x) == "":
            if not allow_empty:
                raise ValueError(f"{name}: node {k} has no label")
            arr[k] = ""
        else:
            arr[k] = str(x)
    return arr


def _group_labels(target_groups: Optional[Sequence[str]], n_targets: int) -> np.ndarray:
    if target_groups is None:
        return np.array([ALL] * n_targets, dtype=object)
    labels = np.asarray([str(x) for x in target_groups], dtype=object)
    if labels.shape != (n_targets,):
        raise ValueError("target_groups needs one label per target")
    if ALL in set(labels.tolist()):
        raise ValueError(f"'{ALL}' is reserved for the group of all targets")
    return labels


def _mean_by_group(values: pd.DataFrame, key: str, value: str, n_pairs: Dict[Tuple[int, str], int],
                   windows: Sequence[int], groups: Sequence[str]) -> pd.DataFrame:
    """Per (window, group, key): sum of `value` over pairs / number of reachable pairs of the group; then the mean
    over windows (window = -1), keys absent from a window counting 0 and windows without a pair of the group left
    out."""
    rows = []
    keys = sorted(values[key].unique().tolist()) if len(values) else []
    for grp in groups:
        sub = values if grp == ALL else values[values["group"] == grp]
        sums = sub.groupby(["window", key])[value].sum()
        per_window = {}
        for w in windows:
            npairs = n_pairs[(w, grp)]
            for k in keys:
                s = float(sums.get((w, k), 0.0))
                per_window[(w, k)] = s / npairs if npairs > 0 else np.nan
                rows.append({"window": w, "group": grp, key: k, "n_pairs": npairs, f"mean_{value}": per_window[(w, k)]})
        for k in keys:
            vals = np.array([per_window[(w, k)] for w in windows])
            rows.append({"window": -1, "group": grp, key: k, "n_pairs": sum(n_pairs[(w, grp)] for w in windows),
                         f"mean_{value}": float(np.nanmean(vals)) if np.isfinite(vals).any() else np.nan})
    return pd.DataFrame(rows, columns=["window", "group", key, "n_pairs", f"mean_{value}"])


def entry_counts(graph: WindowGraph, lengths: np.ndarray, S: np.ndarray, T: np.ndarray, region: np.ndarray,
                 module: np.ndarray, modules: Sequence[str], tol: float) -> Dict[Tuple[int, int], Dict[str, float]]:
    """Q(module; s,t) of report Eq. 23 for every reachable pair of one window.

    sigma~(s,v) counts the shortest s-v paths whose nodes before v all lie outside ``region`` (Eq. 8 restricted to
    predecessors outside the region); Q(M; s,t) = sum over nodes v of module M on a shortest s-t path of
    sigma~(s,v) sigma(v,t) / sigma(s,t). When t lies in the region, every shortest path has exactly one first node in
    the region, so the integer numerators sum to sigma(s,t); this is checked. ``tol`` is the relative tie tolerance;
    the graph uses its own ``tol * max(1, D)`` (:func:`gcpaths.paths.tie_tolerance`), as :func:`optimal_paths` does.
    """
    A = graph.matrix(lengths)
    U, V, Wd = np.r_[graph.i, graph.j], np.r_[graph.j, graph.i], np.r_[lengths, lengths]
    dS = dijkstra(A, directed=False, indices=S)
    dT = dijkstra(A, directed=False, indices=T)
    atol = tie_tolerance(tol, dS[:, T])
    sig_t = [shortest_path_dag(dT[b], int(T[b]), U, V, Wd, atol)[0] for b in range(len(T))]
    out = {}
    for a, s in enumerate(S.tolist()):
        sig_s, inn, starts, ends = shortest_path_dag(dS[a], s, U, V, Wd, atol)
        reach = np.flatnonzero(np.isfinite(dS[a]))
        order = reach[np.argsort(dS[a][reach], kind="stable")].tolist()
        tilde = [0] * graph.n_nodes
        tilde[s] = 1
        for x in order:
            if x != s:
                tot = 0
                for p in inn[starts[x]:ends[x]]:
                    if not region[p]:
                        tot += tilde[p]
                tilde[x] = tot
        for b, t in enumerate(T.tolist()):
            dst = dS[a, t]
            if not np.isfinite(dst):
                continue
            sig = sig_s[t]
            if sig < 1 or sig != sig_t[b][s]:
                raise RuntimeError(f"window {graph.window}: shortest-path counts of pair ({s}, {t}) differ between its "
                                   "two ends (path lengths within about tol of each other); use a smaller tol")
            on = np.isfinite(dS[a]) & np.isfinite(dT[b])
            on[on] = np.abs(dS[a][on] + dT[b][on] - dst) <= atol
            num = dict.fromkeys(modules, 0)
            for v in np.flatnonzero(on & region).tolist():
                num[module[v]] += tilde[v] * sig_t[b][v]
            if region[t] and sum(num.values()) != sig:
                raise RuntimeError(f"window {graph.window}: first-entry counts of pair ({s}, {t}) do not add up")
            out[(s, t)] = {mod: num[mod] / sig for mod in modules}
    return out


def domain_routes(graphs: Union[WindowGraph, Sequence[WindowGraph]], sources: Sequence[int], targets: Sequence[int],
                  domain_of: Sequence[str], module_of: Optional[Sequence[Optional[str]]] = None,
                  target_groups: Optional[Sequence[str]] = None, length: str = "neg_ln_gc", tol: float = 1e-9,
                  seed: int = 0, paths: Optional[OptimalPaths] = None, sep: str = " > ") -> DomainRoutes:
    """Translate optimal paths into protein domains (report Section 4.9).

    Parameters
    ----------
    graphs, sources, targets, length, tol, seed
        As in :func:`gcpaths.paths.optimal_paths`, which is called unless ``paths`` is given (checked).
    domain_of
        Domain label of every node (non-empty strings not containing ``sep``).
    module_of
        Optional entry-region module of every node (e.g. ``"gamma-epsilon"`` for CD3 gamma-epsilon nodes); nodes
        outside the region have ``None`` or ``""``. Sources must lie outside the region and targets inside it, so
        the entry shares of every pair add up to 1. Gives ``entry`` tables.
    target_groups
        Optional label of every target; results are given per group and for all targets (``"all"``).
    sep
        Separator of domains in route strings.

    Notes
    -----
    Routes use the representative path of each pair, which is the optimal path when it is unique (as on the
    GC-weighted graph) and a uniform draw among the optimal paths otherwise. Occupancy and entry shares count every
    optimal path exactly.
    """
    graphs = _validate.graph_list(graphs)
    n = graphs[0].n_nodes
    S, T = _validate.endpoints(sources, targets, n)
    length = _validate.edge_length(length)
    tol = _validate.tolerance(tol)
    windows = tuple(g.window for g in graphs)
    domain = _labels(domain_of, n, "domain_of", allow_empty=False)
    if any(sep in d for d in domain):
        raise ValueError(f"domain labels must not contain the separator {sep!r}")
    group_of_target = dict(zip(T.tolist(), _group_labels(target_groups, len(T)).tolist()))
    groups = tuple(dict.fromkeys(group_of_target.values())) + (() if target_groups is None else (ALL,))
    if paths is None:
        paths = optimal_paths(graphs, S, T, length=length, tol=tol, seed=seed)
    elif (paths.length != length or paths.tol != tol or paths.graph_ids != tuple(g.fingerprint() for g in graphs)
          or not np.array_equal(paths.sources, S) or not np.array_equal(paths.targets, T)):
        raise ValueError("paths was computed for different graphs, endpoints, edge length or tolerance")
    reach = paths.pairs[paths.pairs["reachable"]]
    n_pairs = {}
    for w in windows:
        r = reach[reach["window"] == w]
        for grp in groups:
            n_pairs[(w, grp)] = int(len(r)) if grp == ALL else int((r["target"].map(group_of_target) == grp).sum())

    # routes (Eqs. 20-21)
    routes = pd.DataFrame({"window": reach["window"].to_numpy(), "source": reach["source"].to_numpy(),
                           "target": reach["target"].to_numpy()})
    routes["group"] = routes["target"].map(group_of_target)
    merged = [merge_route([domain[v] for v in p]) for p in reach["path"]]
    routes["route"] = [sep.join(r) for r in merged]
    routes["n_domains"] = [len(r) for r in merged]
    routes["one"] = 1.0
    route_shares = _mean_by_group(routes, "route", "one", n_pairs, windows, groups).rename(
        columns={"mean_one": "share"})
    routes = routes.drop(columns="one")

    # domain occupancy (Eq. 22)
    fr = paths.fractions.copy()
    fr["domain"] = domain[fr["node"].to_numpy()]
    occupancy = (fr.groupby(["window", "source", "target", "domain"], sort=True)["fraction"].sum()
                 .rename("occupancy").reset_index())
    occupancy["group"] = occupancy["target"].map(group_of_target)
    occupancy = occupancy[["window", "source", "target", "group", "domain", "occupancy"]]
    occupancy_mean = _mean_by_group(occupancy, "domain", "occupancy", n_pairs, windows, groups)

    # CD3 entry module (Eq. 23)
    entry = entry_mean = None
    if module_of is not None:
        module = _labels(module_of, n, "module_of", allow_empty=True)
        region = module != ""
        if region[S].any():
            raise ValueError("sources must lie outside the entry region (module_of empty for every source)")
        if not region[T].all():
            raise ValueError("targets must lie in the entry region (module_of labels every target)")
        modules = sorted(set(module[region].tolist()))
        if not modules:
            raise ValueError("module_of labels no node")
        rows = []
        for g in graphs:
            counts = entry_counts(g, g.lengths(length), S, T, region, module, modules, tol)
            for (s, t), shares in counts.items():
                rows.extend({"window": g.window, "source": s, "target": t, "group": group_of_target[t],
                             "module": mod, "share": shares[mod]} for mod in modules)
        entry = pd.DataFrame(rows, columns=["window", "source", "target", "group", "module", "share"])
        entry_mean = _mean_by_group(entry, "module", "share", n_pairs, windows, groups)
    return DomainRoutes(routes=routes, route_shares=route_shares, occupancy=occupancy, occupancy_mean=occupancy_mean,
                        entry=entry, entry_mean=entry_mean)
