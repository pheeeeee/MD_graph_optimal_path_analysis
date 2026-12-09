#!/usr/bin/env python
"""Path maps: optimal source-target paths and routers drawn on a 2D view of the residue graph.

Two maps, one panel per run:

* path usage map: the contacts of the graph (gray) and its residues (colored by a node label such as the part), with
  every edge used by optimal source-target paths drawn in ink, its width proportional to its usage, the share of the
  run's optimal paths (every source-target pair with a path, all windows pooled) that run along it. Tied optimal
  paths are counted exactly: each of the sigma optimal paths of a pair counts 1/sigma (:func:`edge_usage`).
* router map: the same graph with the optimal paths faded, and the routers of a router table
  (../router_ranking/rank_routers.py) as circles whose area grows with their betweenness B, colored by the node label.

Residue positions come from a table (node, x, y, z), for example the mean Cα positions over a trajectory
(:func:`mean_positions`, command ``positions``). They are projected onto the screen plane: ``up`` points up (default:
from the centroid of the targets to the centroid of the sources) and ``right`` to the right (default: the direction of
largest spread perpendicular to ``up``); see :func:`view_axes`.

Command line (input tables of the ``gcpaths`` commands, ../README.md):

    python plotting/path_maps.py positions --topology top.pdb --trajectory traj.xtc --nodes nodes.csv --out pos
    python plotting/path_maps.py paths --edges edges.parquet --nodes nodes.csv --endpoints endpoints.csv \\
        --positions pos/positions.csv --out maps
    python plotting/path_maps.py routers ... --routers routers/top_routers.csv --out maps
    python plotting/path_maps.py paths --runs runs.csv --ncols 4 --out maps        # one panel per row of runs.csv

Every command writes its outputs and a manifest named after them (positions.manifest.json, path_usage.manifest.json,
router_map.manifest.json: parameters, configuration hash, SHA-256 of this script, of the inputs and of the outputs,
versions), so the maps can share one folder, and refuses to overwrite earlier outputs unless given ``--overwrite``.
"""
from __future__ import annotations

import argparse
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from scipy.sparse.csgraph import dijkstra

ROOT = Path(__file__).resolve().parents[1]
if (ROOT / "src" / "gcpaths").is_dir():
    sys.path.insert(0, str(ROOT / "src"))              # the gcpaths source tree next to this folder

import gcpaths as gp  # noqa: E402
from gcpaths import _validate  # noqa: E402
from gcpaths.cli import _load  # noqa: E402  (same input tables as the gcpaths commands)
from gcpaths.io import config_hash, environment, now, read_table, sha256, write_manifest, write_table  # noqa: E402
from gcpaths.paths import shortest_path_dag, tie_tolerance  # noqa: E402

#: Part colors of the study figures: project hues at steps that pass the dataviz palette checks for all pairs on a
#: white surface (TCR blue, pMHC green, CD3 red).
PART_COLORS = {"TCR": "#2a78d6", "pMHC": "#529f36", "CD3": "#b0242b"}
#: Categorical slots 1-3 of the dataviz reference palette (all pairs safe) for other labels, in sorted label order.
SLOT_COLORS = ("#2a78d6", "#eb6834", "#1baf7a")
INK, INK_2, MUTED, EDGE_GRAY, SURFACE = "#0b0b0b", "#52514e", "#898781", "#c3c2b7", "#ffffff"
LW_FULL, LW_MIN = 5.0, 0.2              # line width (pt) of an edge used by 100 % of the paths; thinnest drawn line
LEGEND_SHARES = (0.1, 0.5, 1.0)
ROUTER_AREA = (8.0, 55.0)               # router marker area (pt^2) = a + b * B
LEGEND_B = (0.25, 0.5, 1.0)
RESIDUE_COLUMNS = ("segid", "resid", "resname")
USAGE_COLUMNS = ["node_i", "node_j", "n_paths", "share"]
POSITION_COLUMNS = ["node", "x", "y", "z"]
RC = {"font.size": 8, "axes.titlesize": 8.5, "legend.fontsize": 8, "text.color": INK_2, "axes.titlecolor": INK}
AA1 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
       "HSD": "H", "HSE": "H", "HSP": "H", "HID": "H", "HIE": "H", "HIP": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


# ---------------------------------------------------------------------------------------------------------- data
def edge_usage(graphs: Union[gp.WindowGraph, Sequence[gp.WindowGraph]], sources: Sequence[int],
               targets: Sequence[int], length: str = "neg_ln_gc", tol: float = 1e-9) -> pd.DataFrame:
    """Usage of every edge by the optimal source-target paths, all pairs with a path and all windows pooled.

    Edge u-v carries the optimal s-t paths that step u -> v, where u is a tight predecessor of v in the shortest-path
    DAG of s and v lies on an optimal s-t path (the tests of :func:`gcpaths.optimal_paths`, with the same tie
    tolerance); they are sigma(s,u) sigma(v,t) of the sigma(s,t) optimal paths. ``n_paths`` sums these fractions over
    the pairs with a path and the windows, so it counts every optimal path, each tied path as 1/sigma (an integer when
    every optimal path is unique); ``share`` = n_paths / the number of (window, pair) combinations with a path. The
    fractions of every pair are checked to add up at both ends.

    Returns
    -------
    pandas.DataFrame
        ``node_i, node_j, n_paths, share``, one row per used edge (node_i < node_j), sorted by share (largest first),
        node_i and node_j.
    """
    graphs = _validate.graph_list(graphs)
    S, T = _validate.endpoints(sources, targets, graphs[0].n_nodes)
    length = _validate.edge_length(length)
    tol = _validate.tolerance(tol)
    total: Dict[Tuple[int, int], float] = {}
    n_reach = 0
    for g in graphs:
        L = g.lengths(length)
        A = g.matrix(L)
        dS = dijkstra(A, directed=False, indices=S)
        dT = dijkstra(A, directed=False, indices=T)
        atol = tie_tolerance(tol, dS[:, T])
        U, V, W = np.r_[g.i, g.j], np.r_[g.j, g.i], np.r_[L, L]
        sig_t = [shortest_path_dag(dT[b], int(T[b]), U, V, W, atol)[0] for b in range(len(T))]
        for a, s in enumerate(S.tolist()):
            sig_s, inn, starts, ends = shortest_path_dag(dS[a], s, U, V, W, atol)
            for b, t in enumerate(T.tolist()):
                dst = dS[a, t]
                if not np.isfinite(dst):
                    continue
                sig = sig_s[t]
                if sig < 1 or sig != sig_t[b][s]:
                    raise RuntimeError(f"window {g.window}: shortest-path counts of pair ({s}, {t}) differ between "
                                       "its two ends (path lengths within about tol of each other); use a smaller tol")
                on = np.isfinite(dS[a]) & np.isfinite(dT[b])
                on[on] = np.abs(dS[a][on] + dT[b][on] - dst) <= atol
                out_of_s = into_t = 0
                for v in np.flatnonzero(on).tolist():
                    if v == s:
                        continue
                    to_t = sig_t[b][v]
                    for u in inn[starts[v]:ends[v]]:
                        num = sig_s[u] * to_t
                        key = (u, v) if u < v else (v, u)
                        total[key] = total.get(key, 0.0) + num / sig
                        out_of_s += num if u == s else 0
                        into_t += num if v == t else 0
                if out_of_s != sig or into_t != sig:
                    raise RuntimeError(f"window {g.window}: edge counts of pair ({s}, {t}) do not add up to its "
                                       f"{sig} optimal paths (path lengths within about tol of each other)")
                n_reach += 1
    keys = sorted(total)
    out = pd.DataFrame({"node_i": [k[0] for k in keys], "node_j": [k[1] for k in keys],
                        "n_paths": [total[k] for k in keys]})
    out["share"] = out["n_paths"] / n_reach if n_reach else np.nan
    out = out.sort_values(["share", "node_i", "node_j"], ascending=[False, True, True], ignore_index=True)
    return out.astype({"node_i": np.int64, "node_j": np.int64, "n_paths": np.float64, "share": np.float64})


def contact_edges(graphs: Union[gp.WindowGraph, Sequence[gp.WindowGraph]],
                  min_window_share: float = 0.5) -> pd.DataFrame:
    """Edges present in at least ``min_window_share`` of the windows (the gray background of the maps)."""
    graphs = _validate.graph_list(graphs)
    if not 0 <= min_window_share <= 1:
        raise ValueError(f"min_window_share must lie in [0, 1], got {min_window_share}")
    count: Dict[Tuple[int, int], int] = {}
    for g in graphs:
        for e in zip(g.i.tolist(), g.j.tolist()):
            count[e] = count.get(e, 0) + 1
    keep = sorted(e for e, c in count.items() if c / len(graphs) >= min_window_share)
    return pd.DataFrame(keep, columns=["node_i", "node_j"], dtype=np.int64)


# ---------------------------------------------------------------------------------------------------- positions
def positions_array(positions: pd.DataFrame, n_nodes: int) -> np.ndarray:
    """Positions table (node 0 .. N-1, x, y, z) -> array [node, xyz], checked."""
    missing = [c for c in POSITION_COLUMNS if c not in positions.columns]
    if missing:
        raise ValueError(f"positions lacks columns {missing}")
    node = positions["node"].to_numpy()
    if not np.issubdtype(node.dtype, np.integer) or not np.array_equal(np.sort(node), np.arange(n_nodes)):
        raise ValueError(f"positions needs one row for every node 0 .. {n_nodes - 1}")
    P = positions.set_index("node").sort_index()[["x", "y", "z"]].to_numpy(dtype=np.float64)
    if not np.isfinite(P).all():
        raise ValueError("positions must be finite")
    return P


def _kabsch(X: np.ndarray, Y: np.ndarray) -> np.ndarray:
    """Rotation R minimizing |X R - Y| for centered point sets X and Y (one point per row)."""
    U, _, Vt = np.linalg.svd(X.T @ Y)
    d = 1.0 if np.linalg.det(U @ Vt) >= 0 else -1.0
    return U @ np.diag([1.0, 1.0, d]) @ Vt


def mean_positions(topology, trajectory: Optional[Union[str, Path]], nodes: pd.DataFrame,
                   start: Optional[int] = None, stop: Optional[int] = None, step: Optional[int] = None,
                   selection: str = "name CA", align: bool = True) -> pd.DataFrame:
    """Mean position of every node over the trajectory frames ``start:stop:step``, as a positions table (MDAnalysis).

    ``topology`` and ``trajectory`` are file paths, or ``topology`` is an MDAnalysis Universe and ``trajectory`` is
    None. Nodes are matched to the atoms of ``selection`` (one atom per residue) by the ``segid`` and ``resid`` of the
    node table. With ``align=True`` every frame is first superposed onto the first frame used (least-squares fit of
    the node atoms), so rotations of the whole complex do not blur the mean; the orientation of that first frame is
    kept. A trajectory that is already aligned can be averaged as it is with ``align=False``.
    """
    try:
        import MDAnalysis as mda
    except ImportError as err:  # pragma: no cover - depends on the environment
        raise ImportError("mean_positions needs MDAnalysis (pip install MDAnalysis)") from err
    for c in ("node", "segid", "resid"):
        if c not in nodes.columns:
            raise ValueError(f"nodes needs a {c!r} column")
    nodes = nodes.sort_values("node")
    if not np.array_equal(nodes["node"].to_numpy(), np.arange(len(nodes))):
        raise ValueError("nodes must be numbered 0 .. N-1, each node once")
    if isinstance(topology, mda.Universe):
        if trajectory is not None:
            raise ValueError("give a Universe without a trajectory, or a topology and a trajectory file")
        u = topology
    else:
        u = mda.Universe(str(topology), str(trajectory))
    atoms = u.select_atoms(selection)
    keys = list(zip(atoms.segids.tolist(), atoms.resids.tolist()))
    if len(set(keys)) != len(keys):
        raise ValueError(f"selection {selection!r} has more than one atom for some (segid, resid)")
    index = {k: a for a, k in enumerate(keys)}
    try:
        sel = np.array([index[(str(s), int(r))] for s, r in zip(nodes["segid"], nodes["resid"])], dtype=np.int64)
    except KeyError as err:
        raise ValueError(f"residue (segid, resid) = {err.args[0]} has no atom in selection {selection!r}") from None
    total = np.zeros((len(sel), 3))
    ref = ref_center = None
    n_frames = 0
    for _ in u.trajectory[slice(start, stop, step)]:
        X = atoms.positions[sel].astype(np.float64)
        if align:
            c = X.mean(axis=0)
            if ref is None:
                ref, ref_center = X - c, c
            else:
                X = (X - c) @ _kabsch(X - c, ref) + ref_center
        total += X
        n_frames += 1
    if n_frames == 0:
        raise ValueError(f"no frame in {start}:{stop}:{step} of a trajectory with {len(u.trajectory)} frames")
    mean = total / n_frames
    return pd.DataFrame({"node": nodes["node"].to_numpy(dtype=np.int64), "x": mean[:, 0], "y": mean[:, 1],
                         "z": mean[:, 2]})


def _unit(v, name: str) -> np.ndarray:
    v = np.asarray(v, dtype=np.float64)
    if v.shape != (3,) or not np.isfinite(v).all():
        raise ValueError(f"{name} must be three finite numbers")
    norm = float(np.linalg.norm(v))
    if norm == 0:
        raise ValueError(f"{name} must not be zero")
    return v / norm


def _principal_axis(Q: np.ndarray) -> np.ndarray:
    """Direction of largest spread of the centered rows of Q; its largest component is made positive."""
    v = np.linalg.eigh(Q.T @ Q)[1][:, -1]
    return v if v[np.argmax(np.abs(v))] > 0 else -v


def view_axes(P: np.ndarray, up=None, right=None, sources: Optional[Sequence[int]] = None,
              targets: Optional[Sequence[int]] = None) -> Tuple[np.ndarray, np.ndarray]:
    """Unit screen axes ``(right, up)`` of the positions P [node, xyz].

    ``up`` (3 numbers) points up on the screen; by default from the centroid of the targets to the centroid of the
    sources (sources on top), or the direction of largest spread without endpoints. ``right`` (3 numbers) is made
    perpendicular to ``up``; by default the direction of largest spread perpendicular to ``up``, its largest component
    positive. The defaults depend on the data, so runs drawn side by side should share explicit vectors.
    """
    P = np.asarray(P, dtype=np.float64)
    Q = P - P.mean(axis=0)
    if up is None:
        if sources is not None and targets is not None:
            up = P[np.asarray(sources)].mean(axis=0) - P[np.asarray(targets)].mean(axis=0)
        else:
            up = _principal_axis(Q)
    up = _unit(up, "up")
    right = _principal_axis(Q - np.outer(Q @ up, up)) if right is None else _unit(right, "right")
    right = right - right.dot(up) * up
    if np.linalg.norm(right) < 1e-6:
        raise ValueError("right must not be parallel to up")
    return right / np.linalg.norm(right), up


def project(P: np.ndarray, right: np.ndarray, up: np.ndarray) -> np.ndarray:
    """Screen coordinates [node, (x, y)] of the positions, centered on their mean: x along ``right``, y along ``up``."""
    P = np.asarray(P, dtype=np.float64)
    return (P - P.mean(axis=0)) @ np.array([right, up]).T


def chain_axis(P: np.ndarray, segid: Sequence[str], targets: Sequence[int], target_groups: Sequence[str],
               from_groups: Sequence[str], to_groups: Sequence[str]) -> np.ndarray:
    """Vector from the centroid of the chains (segid) that hold the targets of ``from_groups`` to the centroid of the
    chains that hold the targets of ``to_groups``; e.g. the CD3δε -> CD3γε direction of the TCR-CD3 study figures."""
    segid = np.asarray([str(s) for s in segid], dtype=object)
    groups = np.asarray([str(x) for x in target_groups], dtype=object)
    T = np.asarray(targets, dtype=np.int64)
    if groups.shape != T.shape:
        raise ValueError("target_groups needs one label per target")

    def centroid(gs):
        chains = set(segid[T[np.isin(groups, list(gs))]].tolist())
        if not chains:
            raise ValueError(f"no target in groups {list(gs)}")
        return np.asarray(P)[np.isin(segid, list(chains))].mean(axis=0)

    return centroid(to_groups) - centroid(from_groups)


# --------------------------------------------------------------------------------------------------------- panels
@dataclass(frozen=True)
class Panel:
    """What one map panel draws: screen positions ``xy`` [node, (x, y)], background ``contacts`` (node_i, node_j),
    ``usage`` (:func:`edge_usage`), ``sources``, ``targets``, node ``labels`` (colors; None: one neutral color) and
    ``title``."""

    xy: np.ndarray
    contacts: pd.DataFrame
    usage: pd.DataFrame
    sources: np.ndarray
    targets: np.ndarray
    labels: Optional[np.ndarray] = None
    title: str = ""


def make_panel(graphs: Union[gp.WindowGraph, Sequence[gp.WindowGraph]], sources: Sequence[int],
               targets: Sequence[int], positions: pd.DataFrame, labels: Optional[Sequence[str]] = None, up=None,
               right=None, length: str = "neg_ln_gc", tol: float = 1e-9, min_window_share: float = 0.5,
               title: str = "") -> Panel:
    """Panel of one run: positions projected by :func:`view_axes` / :func:`project`, contacts in at least
    ``min_window_share`` of the windows (:func:`contact_edges`) and the usage of the optimal paths
    (:func:`edge_usage`, edge length ``length``)."""
    graphs = _validate.graph_list(graphs)
    n = graphs[0].n_nodes
    S, T = _validate.endpoints(sources, targets, n)
    P = positions_array(positions, n)
    if labels is not None:
        labels = np.asarray(["" if x is None or (not isinstance(x, str) and pd.isna(x)) else str(x) for x in labels],
                            dtype=object)
        if labels.shape != (n,):
            raise ValueError(f"labels needs one entry per node ({n})")
    r, u = view_axes(P, up, right, S, T)
    return Panel(xy=project(P, r, u), contacts=contact_edges(graphs, min_window_share),
                 usage=edge_usage(graphs, S, T, length=length, tol=tol), sources=S, targets=T, labels=labels,
                 title=title)


def label_colors(labels: Optional[Sequence[str]], colors: Optional[Dict[str, str]] = None) -> Dict[str, str]:
    """Color of every node label ("" = no label, drawn neutral): ``colors`` when given (it must cover every label),
    else :data:`PART_COLORS` when every label is TCR, pMHC or CD3, else :data:`SLOT_COLORS` in sorted label order.
    More than three labels need ``colors``: more default hues are not safe for colorblind readers on a map where any
    two residues can sit side by side."""
    present = sorted({str(x) for x in labels} - {""}) if labels is not None else []
    if colors is not None:
        missing = [x for x in present if x not in colors]
        if missing:
            raise ValueError(f"colors has no color for the labels {missing}")
        return {x: colors[x] for x in present}
    if all(x in PART_COLORS for x in present):
        return {x: c for x, c in PART_COLORS.items() if x in present}
    if len(present) > len(SLOT_COLORS):
        raise ValueError(f"{len(present)} node labels {present}: give their colors (at most {len(SLOT_COLORS)} "
                         "default hues)")
    return dict(zip(present, SLOT_COLORS))


def _router_table(routers: pd.DataFrame, n_nodes: int) -> pd.DataFrame:
    missing = [c for c in ("node", "betweenness") if c not in routers.columns]
    if missing:
        raise ValueError(f"routers lacks columns {missing} (router_ranking/rank_routers.py output)")
    node = routers["node"].to_numpy()
    if not np.issubdtype(node.dtype, np.integer) or (node < 0).any() or (node >= n_nodes).any():
        raise ValueError(f"router nodes must be integers in 0 .. {n_nodes - 1}")
    if len(np.unique(node)) != len(node):
        raise ValueError("a router appears more than once")
    B = routers["betweenness"].to_numpy(dtype=np.float64)
    if not np.isfinite(B).all() or (B < 0).any() or (B > 1 + 1e-12).any():
        raise ValueError("router betweenness must lie in [0, 1]")
    return routers


def _router_label(row) -> str:
    """Short residue id of a router, e.g. "B:R204" (chain, one-letter residue, number); the node id otherwise."""
    if "resid" not in row or pd.isna(row["resid"]):
        return str(int(row["node"]))
    res = AA1.get(str(row.get("resname", "")).upper(), str(row.get("resname", ""))) if "resname" in row else ""
    chain = f"{row['segid']}:" if "segid" in row and not pd.isna(row["segid"]) else ""
    return f"{chain}{res}{int(row['resid'])}"


def _draw_base(ax, panel: Panel, colors: Dict[str, str], dot_size: float, dot_alpha: float) -> None:
    from matplotlib.collections import LineCollection
    xy, c = panel.xy, panel.contacts
    if len(c):
        ax.add_collection(LineCollection(np.stack([xy[c.node_i], xy[c.node_j]], axis=1), colors=EDGE_GRAY,
                                         linewidths=0.25, zorder=1))
    groups = [(MUTED, np.ones(len(xy), dtype=bool))] if panel.labels is None else (
        [(MUTED, ~np.isin(panel.labels, list(colors)))] + [(col, panel.labels == lab) for lab, col in colors.items()])
    for col, m in groups:
        if m.any():
            ax.scatter(xy[m, 0], xy[m, 1], s=dot_size, c=col, linewidths=0, alpha=dot_alpha, zorder=2)


def _draw_paths(ax, panel: Panel, color: str, scale: float = 1.0, alpha: float = 1.0) -> None:
    from matplotlib.collections import LineCollection
    u = panel.usage.sort_values("share", kind="stable")          # most used edges drawn last (on top)
    if len(u):
        ax.add_collection(LineCollection(np.stack([panel.xy[u.node_i], panel.xy[u.node_j]], axis=1), colors=color,
                                         linewidths=np.maximum(LW_FULL * u["share"].to_numpy(), LW_MIN) * scale,
                                         capstyle="round", alpha=alpha, zorder=3))


def _draw_endpoints(ax, panel: Panel, scale: float = 1.0) -> None:
    xy, s, t = panel.xy, panel.sources, panel.targets
    ax.scatter(xy[t, 0], xy[t, 1], s=13 * scale, marker="D", c=SURFACE, edgecolors=INK, linewidths=0.7 * scale,
               zorder=4)
    ax.scatter(xy[s, 0], xy[s, 1], s=30 * scale, marker="*", c=INK, edgecolors=SURFACE, linewidths=0.3, zorder=4)


def _frame(ax, panel: Panel) -> None:
    ax.set_title(panel.title, loc="left")
    ax.set_aspect("equal")
    ax.axis("off")
    ax.autoscale_view()


def draw_path_usage(ax, panel: Panel, colors: Optional[Dict[str, str]] = None) -> None:
    """Path usage map of one panel on a matplotlib Axes (line width = share of the optimal paths along the edge)."""
    _draw_base(ax, panel, label_colors(panel.labels, colors), 1.2, 0.55)
    _draw_paths(ax, panel, INK)
    _draw_endpoints(ax, panel)
    _frame(ax, panel)


def _router_labels(ax, panel: Panel, routers: pd.DataFrame, label_top: int, fontsize: float = 5.0) -> None:
    """Residue ids of the routers ranked <= ``label_top``, right of their circles. Labels are placed from the top down
    in the current frame of the axes; a label that would overlap one placed before moves down or up by whole line
    heights and gets a leader line to its circle."""
    from matplotlib import patheffects
    if "rank" not in routers.columns:
        raise ValueError("label_top needs a 'rank' column in routers")
    rows = routers[routers["rank"] <= label_top]
    if rows.empty:
        return
    anchor = ax.transData.transform(panel.xy[rows["node"].to_numpy()]) * 72.0 / ax.figure.dpi      # points
    h, placed = 1.35 * fontsize, []
    halo = [patheffects.withStroke(linewidth=1.6, foreground=SURFACE)]
    for k in np.argsort(-anchor[:, 1], kind="stable"):
        row = rows.iloc[k]
        text = _router_label(row)
        x0, w = anchor[k, 0] + 4.0, 0.6 * fontsize * len(text)
        for dy in (0.0, -h, h, -2 * h, 2 * h, -3 * h, 3 * h, -4 * h, 4 * h):
            y = anchor[k, 1] + dy
            if all(x0 + w < a or b < x0 or y + h / 2 < c or d < y - h / 2 for a, b, c, d in placed):
                break
        placed.append((x0, x0 + w, y - h / 2, y + h / 2))
        radius = 0.5 * math.sqrt(ROUTER_AREA[0] + ROUTER_AREA[1] * float(row["betweenness"]))
        ax.annotate(text, panel.xy[int(row["node"])], xytext=(4.0, dy), textcoords="offset points", ha="left",
                    va="center", fontsize=fontsize, color=INK, path_effects=halo, zorder=6,
                    arrowprops=None if dy == 0 else dict(arrowstyle="-", lw=0.3, color=MUTED, shrinkA=0,
                                                          shrinkB=radius))


def draw_router_map(ax, panel: Panel, routers: pd.DataFrame, colors: Optional[Dict[str, str]] = None,
                    label_top: int = 0) -> None:
    """Router map of one panel on a matplotlib Axes: optimal paths faded, routers as circles of area
    ``8 + 55 B`` pt^2 colored by node label; the routers ranked <= ``label_top`` (column ``rank``) get their residue id
    (e.g. "B:R204"), placed for the axes limits at the time of the call."""
    colors = label_colors(panel.labels, colors)
    r = _router_table(routers, len(panel.xy)).sort_values("betweenness", kind="stable")   # largest drawn last
    _draw_base(ax, panel, colors, 1.0, 0.45)
    _draw_paths(ax, panel, MUTED, scale=0.8, alpha=0.6)
    _draw_endpoints(ax, panel, scale=0.7)
    node = r["node"].to_numpy()
    fill = [MUTED if panel.labels is None else colors.get(panel.labels[v], MUTED) for v in node]
    ax.scatter(panel.xy[node, 0], panel.xy[node, 1], s=ROUTER_AREA[0] + ROUTER_AREA[1] * r["betweenness"].to_numpy(),
               c=fill, edgecolors=SURFACE, linewidths=0.6, zorder=5)
    _frame(ax, panel)
    if label_top > 0:
        _router_labels(ax, panel, r, label_top)


def map_figure(panels: Sequence[Panel], kind: str = "paths", routers: Optional[Sequence[pd.DataFrame]] = None,
               ncols: int = 4, colors: Optional[Dict[str, str]] = None, label_top: int = 0, scale_bar: float = 50.0,
               unit: str = "Å", panel_width: Optional[float] = None):
    """Figure of path usage maps (``kind="paths"``) or router maps (``kind="routers"``, one router table per panel),
    ``ncols`` panels per row on one common scale, with a legend and a scale bar of ``scale_bar`` position units
    (0: none) in the first panel. Colors are assigned once for all panels (:func:`label_colors`). Returns a
    matplotlib Figure (``fig.savefig(path, dpi=300)``)."""
    import matplotlib
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    if kind not in ("paths", "routers"):
        raise ValueError(f"kind must be 'paths' or 'routers', got {kind!r}")
    if not panels:
        raise ValueError("need at least one panel")
    if kind == "routers" and (routers is None or len(routers) != len(panels)):
        raise ValueError("kind='routers' needs one router table per panel")
    labelled = [p.labels for p in panels if p.labels is not None]
    colors = label_colors(np.concatenate(labelled) if labelled else None, colors)
    ncols = max(1, min(int(ncols), len(panels)))
    nrows = math.ceil(len(panels) / ncols)
    allxy = np.vstack([p.xy for p in panels])
    pad = 0.02 * float(np.ptp(allxy, axis=0).max())
    (x0, y0), (x1, y1) = allxy.min(axis=0) - pad, allxy.max(axis=0) + pad
    width = panel_width or (1.625 if ncols >= 3 else 2.4)
    legend_h = 0.62 if kind == "paths" else 0.55
    with matplotlib.rc_context(RC):
        fig = Figure(figsize=(width * ncols, nrows * (width * (y1 - y0) / (x1 - x0) + 0.25) + legend_h))
        axes = fig.subplots(nrows, ncols, squeeze=False)
        for k, ax in enumerate(axes.flat):
            if k >= len(panels):
                ax.axis("off")
                continue
            if kind == "paths":
                draw_path_usage(ax, panels[k], colors)
            else:
                draw_router_map(ax, panels[k], routers[k], colors)
            ax.set_xlim(x0, x1)
            ax.set_ylim(y0, y1)
        if 0 < scale_bar <= 0.9 * (x1 - x0):
            ax, h = axes.flat[0], y1 - y0
            ax.plot([x1 - pad - scale_bar, x1 - pad], [y1 - 0.03 * h] * 2, color=INK_2, lw=1, solid_capstyle="butt")
            ax.text(x1 - pad - scale_bar / 2, y1 - 0.02 * h, f"{scale_bar:g} {unit}", ha="center", va="bottom",
                    fontsize=7)
        parts = [Line2D([], [], ls="", marker="o", ms=3.5, color=c, alpha=0.8, label=lab) for lab, c in colors.items()]
        ends = [Line2D([], [], ls="", marker="*", ms=8, mfc=INK, mec=SURFACE, mew=0.3, label="sources"),
                Line2D([], [], ls="", marker="D", ms=4.5, mfc=SURFACE, mec=INK, mew=0.7, label="targets")]
        if kind == "paths":
            fig.legend(handles=parts + ends, loc="upper center", ncol=len(parts) + 2, frameon=False,
                       bbox_to_anchor=(0.5, 1.0))
            widths = [Line2D([], [], color=INK, lw=LW_FULL * f, solid_capstyle="round", label=f"{100 * f:.0f}% of paths")
                      for f in LEGEND_SHARES]
            fig.legend(handles=widths, loc="upper center", ncol=3, frameon=False, handlelength=2.4, columnspacing=1.8,
                       bbox_to_anchor=(0.5, 1.0 - 0.27 / fig.get_figheight()))
        else:
            present = sorted({panels[k].labels[v] for k in range(len(panels)) if panels[k].labels is not None
                              for v in routers[k]["node"].to_numpy()} & set(colors), key=list(colors).index)
            handles = [Line2D([], [], ls="", marker="o", ms=math.sqrt(ROUTER_AREA[0] + ROUTER_AREA[1] * b), mfc=MUTED,
                              mec=SURFACE, mew=0.6, label=f"router, $B$ = {100 * b:.0f}%") for b in LEGEND_B]
            handles += [Line2D([], [], ls="", marker="o", ms=5, mfc=colors[g], mec=SURFACE, mew=0.6,
                               label=f"{g} router") for g in present]
            handles += [Line2D([], [], color=MUTED, lw=2, alpha=0.6, label="optimal paths")] + ends
            fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, fontsize=7,
                       bbox_to_anchor=(0.5, 1.0))
        fig.tight_layout(rect=(0, 0, 1, 1 - legend_h / fig.get_figheight()), h_pad=1.2, w_pad=0.2)
        if kind == "routers" and label_top > 0:            # labels placed in the final frame of every panel
            for ax, panel, r in zip(axes.flat, panels, routers):
                _router_labels(ax, panel, r.sort_values("betweenness", kind="stable"), label_top)
    return fig


# ---------------------------------------------------------------------------------------------- command line
def _vector(spec: Optional[str], name: str) -> Optional[np.ndarray]:
    if spec is None:
        return None
    try:
        v = [float(x) for x in spec.split(",")]
    except ValueError:
        raise SystemExit(f"--{name} must be three comma-separated numbers or groups 'A,B>C,D', got {spec!r}")
    if len(v) != 3:
        raise SystemExit(f"--{name} must be three comma-separated numbers, got {spec!r}")
    return np.array(v)


def _right(spec: Optional[str], P: np.ndarray, nodes: pd.DataFrame, T: np.ndarray, groups) -> Optional[np.ndarray]:
    """--right: three numbers, or 'A,B>C,D' = the axis from the chains holding the targets of groups A, B to the chains
    holding the targets of groups C, D (:func:`chain_axis`)."""
    if spec is None or ">" not in spec:
        return _vector(spec, "right")
    if groups is None or "segid" not in nodes.columns:
        raise SystemExit("--right 'A,B>C,D' needs target groups in --endpoints and a 'segid' column in --nodes")
    a, b = (part.split(",") for part in spec.split(">", 1))
    return chain_axis(P, nodes["segid"].to_numpy(), T, groups, [x.strip() for x in a], [x.strip() for x in b])


def _colors(spec: Optional[str]) -> Optional[Dict[str, str]]:
    if not spec:
        return None
    try:
        return {k.strip(): v.strip() for k, v in (item.split("=", 1) for item in spec.split(",") if item.strip())}
    except ValueError:
        raise SystemExit(f"--colors must look like 'TCR=#2a78d6,CD3=#b0242b', got {spec!r}")


def _runs(args) -> List[dict]:
    """Inputs of every panel: the rows of --runs (relative paths taken from the folder of runs.csv) or the single run
    given by --edges, --nodes, --endpoints, --positions [, --routers]."""
    keys = ["edges", "nodes", "endpoints", "positions"] + (["routers"] if args.command == "routers" else [])
    if args.runs:
        runs = read_table(args.runs)
        missing = [c for c in ["title"] + keys if c not in runs.columns]
        if missing:
            raise SystemExit(f"{args.runs}: needs the columns {missing}")
        base = Path(args.runs).resolve().parent
        return [{"title": str(r["title"]), **{k: str(base / str(r[k])) if not Path(str(r[k])).is_absolute()
                                              else str(r[k]) for k in keys}} for _, r in runs.iterrows()]
    missing = [k for k in keys if getattr(args, k) is None]
    if missing:
        raise SystemExit("give --runs, or " + ", ".join(f"--{k}" for k in missing))
    return [{"title": args.title or "", **{k: getattr(args, k) for k in keys}}]


def _outputs(args, names: List[str], manifest: str) -> List[Path]:
    """Output paths in --out (created), the manifest last; refuses to overwrite existing outputs without --overwrite."""
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    paths = [out / x for x in names] + [out / manifest]
    existing = [p for p in paths if p.exists()]
    if existing and not args.overwrite:
        raise SystemExit(f"outputs exist (use --overwrite): {', '.join(str(p) for p in existing)}")
    return paths


def _cmd_maps(args) -> None:
    created = now()
    runs = _runs(args)
    paths = args.command == "paths"
    stem = "path_usage" if paths else "router_map"
    f_files = _outputs(args, [f"{stem}.{args.format}"] + (["edge_usage.csv"] if paths else []),
                       f"{stem}.manifest.json")
    up, colors = _vector(args.up, "up"), _colors(args.colors)
    panels, routers, tables = [], [], []
    for run in runs:
        graphs, nodes, S, T, groups = _load(SimpleNamespace(**run))
        col = args.color_column or ("region" if "region" in nodes.columns else None)
        if col is not None and col not in nodes.columns:
            raise SystemExit(f"{run['nodes']}: no column {col!r} (--color-column)")
        positions = read_table(run["positions"])
        P = positions_array(positions, len(nodes))
        panel = make_panel(graphs, S, T, positions, labels=None if col is None else nodes[col],
                           up=up, right=_right(args.right, P, nodes, T, groups), length=args.length, tol=args.tol,
                           min_window_share=args.min_window_share, title=run["title"])
        panels.append(panel)
        if not paths:
            routers.append(_router_table(read_table(run["routers"]), len(nodes)))
        else:
            u = panel.usage.copy()
            for end in ("i", "j"):
                for c in RESIDUE_COLUMNS:
                    if c in nodes.columns:
                        u[f"{c}_{end}"] = nodes[c].to_numpy()[u[f"node_{end}"].to_numpy()]
            u.insert(0, "title", run["title"])
            tables.append(u)
    fig = map_figure(panels, kind=args.command, routers=routers or None, ncols=args.ncols, colors=colors,
                     label_top=args.label_top, scale_bar=args.scale_bar, unit=args.unit)
    fig.savefig(f_files[0], dpi=args.dpi)
    if paths:
        write_table(pd.concat(tables, ignore_index=True), f_files[1])
    config = {"command": args.command, "length": args.length, "tol": args.tol, "up": args.up, "right": args.right,
              "color_column": args.color_column, "colors": args.colors, "min_window_share": args.min_window_share,
              "ncols": args.ncols, "scale_bar": args.scale_bar, "unit": args.unit, "label_top": args.label_top,
              "dpi": args.dpi, "format": args.format}
    inputs = [{"title": r["title"], **{k: {"path": r[k], "sha256": sha256(r[k])} for k in r if k != "title"}}
              for r in runs]
    _manifest(f_files[-1], args.command, config, inputs, f_files[:-1], created,
              {"n_panels": len(panels), "n_edges_used": [int(len(p.usage)) for p in panels]})


def _cmd_positions(args) -> None:
    created = now()
    nodes = read_table(args.nodes)
    f_out, f_manifest = _outputs(args, ["positions.csv"], "positions.manifest.json")
    pos = mean_positions(args.topology, args.trajectory, nodes, start=args.start, stop=args.stop, step=args.step,
                         selection=args.selection, align=not args.no_align)
    write_table(pos, f_out)
    config = {"command": "positions", "start": args.start, "stop": args.stop, "step": args.step,
              "selection": args.selection, "align": not args.no_align}
    inputs = [{k: {"path": str(getattr(args, k)), "sha256": sha256(getattr(args, k))}
               for k in ("topology", "trajectory", "nodes")}]
    _manifest(f_manifest, "positions", config, inputs, [f_out], created, {"n_nodes": len(pos)})


def _manifest(path: Path, command: str, config: dict, inputs: list, files: List[Path], created: str,
              results: dict) -> None:
    import matplotlib
    script = Path(__file__).resolve()
    env = environment()
    env["matplotlib"] = matplotlib.__version__
    try:
        import MDAnalysis
        env["MDAnalysis"] = MDAnalysis.__version__
    except ImportError:  # pragma: no cover - depends on the environment
        pass
    write_manifest(path, {
        "tool": "gcpaths", "version": gp.__version__, "command": f"path_maps {command}",
        "script": {"path": str(script.relative_to(ROOT)), "sha256": sha256(script)},
        "config": config, "config_hash": config_hash(config), "inputs": inputs,
        "outputs": {p.name: {"sha256": sha256(p)} for p in files}, "results": results,
        "environment": env, "created": created, "finished": now()})


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="path_maps.py", description=__doc__.split("\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    sp = sub.add_parser("positions", help="mean node positions over a trajectory (MDAnalysis)")
    sp.add_argument("--topology", required=True, help="topology or structure file (e.g. .pdb)")
    sp.add_argument("--trajectory", required=True, help="trajectory file (e.g. .xtc)")
    sp.add_argument("--nodes", required=True, help="node table: node (0..N-1), segid, resid")
    sp.add_argument("--out", required=True, help="output directory")
    sp.add_argument("--start", type=int, default=None, help="first frame (default: first)")
    sp.add_argument("--stop", type=int, default=None, help="frame after the last one (default: end)")
    sp.add_argument("--step", type=int, default=None, help="use every STEP-th frame (default 1)")
    sp.add_argument("--selection", default="name CA", help="MDAnalysis selection, one atom per node residue")
    sp.add_argument("--no-align", action="store_true", help="average the frames as they are (already aligned)")
    sp.add_argument("--overwrite", action="store_true", help="replace existing outputs")
    sp.set_defaults(func=_cmd_positions)
    for name, text in (("paths", "path usage map"), ("routers", "router map")):
        sp = sub.add_parser(name, help=text)
        sp.add_argument("--runs", help="table with one row per panel: title, edges, nodes, endpoints, positions"
                                       + (", routers" if name == "routers" else ""))
        sp.add_argument("--edges", help="edge table: window, node_i, node_j, gc (one run, without --runs)")
        sp.add_argument("--nodes", help="node table: node (0..N-1) [, region, segid, resid, resname]")
        sp.add_argument("--endpoints", help="endpoint table: node, role [, group]")
        sp.add_argument("--positions", help="positions table: node, x, y, z (e.g. from the positions command)")
        if name == "routers":
            sp.add_argument("--routers", help="router table: node, betweenness [, rank, segid, resid, resname] "
                                              "(router_ranking/rank_routers.py)")
            sp.add_argument("--label-top", type=int, default=0, help="label the routers ranked <= N (default 0)")
        sp.add_argument("--title", default="", help="panel title (one run)")
        sp.add_argument("--out", required=True, help="output directory")
        sp.add_argument("--length", choices=list(gp.EDGE_LENGTHS), default="neg_ln_gc", help="edge length")
        sp.add_argument("--tol", type=float, default=1e-9, help="tie tolerance tau, as in the gcpaths commands")
        sp.add_argument("--up", help="screen up as 'x,y,z' (default: from the targets to the sources)")
        sp.add_argument("--right", help="screen right as 'x,y,z', or 'A,B>C,D': from the chains holding the targets "
                                        "of groups A, B to those of groups C, D (default: largest spread)")
        sp.add_argument("--color-column", help="node column that colors the residues (default: region, if present)")
        sp.add_argument("--colors", help="colors of the labels, e.g. 'TCR=#2a78d6,CD3=#b0242b'")
        sp.add_argument("--min-window-share", type=float, default=0.5,
                        help="draw the contacts present in at least this share of the windows (default 0.5)")
        sp.add_argument("--ncols", type=int, default=4, help="panels per row (default 4)")
        sp.add_argument("--scale-bar", type=float, default=50.0, help="scale bar length in position units (0: none)")
        sp.add_argument("--unit", default="Å", help="position unit for the scale bar (default Å)")
        sp.add_argument("--dpi", type=int, default=300)
        sp.add_argument("--format", choices=["png", "pdf", "svg"], default="png")
        sp.add_argument("--overwrite", action="store_true", help="replace existing outputs")
        sp.set_defaults(func=_cmd_maps)
        if name == "paths":
            sp.set_defaults(label_top=0)
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    args.func(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
