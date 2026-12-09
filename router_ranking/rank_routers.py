#!/usr/bin/env python
"""Router ranking: residues ranked by their source-target betweenness, with node and residue ids.

A router is a residue, neither a source nor a target, that carries optimal source-target paths. Residues are ranked
by B, the run value of :func:`gcpaths.source_target_betweenness` (mean over the windows of the fraction of optimal
source-target paths through the residue; ../docs/methods.md, Section 3), largest first:

* candidates: residues that are neither sources nor targets and have B > eps (B = 0: on no optimal path; B is
  undefined, NaN, when the residue has no source-target pair with a path in some window);
* competition ranking: rank = 1 + number of candidates whose B is larger by more than eps, so residues with equal B
  share a rank and the next rank skips (1, 2, 2, 4);
* every candidate with rank <= top is kept, so ties at the cutoff can give more than ``top`` rows.

Command line (the input tables of the ``gcpaths`` commands, ../README.md):

    python router_ranking/rank_routers.py --edges edges.parquet --nodes nodes.csv --endpoints endpoints.csv \\
        --out results/routers [--top 20] [--length neg_ln_gc|unit] [--residue-columns segid,resid,resname]

writes ``<out>/top_routers.csv`` and ``<out>/manifest.json`` (parameters, configuration hash, SHA-256 of this script,
the inputs and the output, versions) and refuses to overwrite them unless given ``--overwrite``.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Optional, Sequence, Union

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if (ROOT / "src" / "gcpaths").is_dir():
    sys.path.insert(0, str(ROOT / "src"))              # the gcpaths source tree next to this folder

import gcpaths as gp  # noqa: E402
from gcpaths import _validate  # noqa: E402
from gcpaths.cli import _load, _outputs  # noqa: E402  (same input tables and overwrite rule as the gcpaths commands)
from gcpaths.io import config_hash, environment, now, sha256, write_manifest, write_table  # noqa: E402

#: Residue id columns copied from the node table by default.
RESIDUE_COLUMNS = ("segid", "resid", "resname")
#: Columns after the residue columns: run value of B, windows with the residue on an optimal path, windows of the run.
VALUE_COLUMNS = ["betweenness", "n_windows_on_path", "n_windows"]
OUTPUT = "top_routers.csv"


def _top(top: int) -> int:
    if isinstance(top, bool) or not isinstance(top, (int, np.integer)) or top < 1:
        raise ValueError(f"top must be a positive integer, got {top!r}")
    return int(top)


def _residues(nodes: pd.DataFrame, residue_columns: Sequence[str]) -> pd.DataFrame:
    """The residue columns of the node table, indexed by node 0 .. N-1 (checked)."""
    cols = list(residue_columns)
    if "node" not in nodes.columns:
        raise ValueError("nodes needs a 'node' column")
    clash = [c for c in cols if c in ("rank", "node", *VALUE_COLUMNS)]
    if clash:
        raise ValueError(f"residue columns {clash} clash with output columns")
    if len(set(cols)) != len(cols):
        raise ValueError(f"residue columns {cols} name a column more than once")
    missing = [c for c in cols if c not in nodes.columns]
    if missing:
        raise ValueError(f"nodes lacks the residue columns {missing}; choose others with residue_columns")
    node = nodes["node"].to_numpy()
    if not np.issubdtype(node.dtype, np.integer) or not np.array_equal(np.sort(node), np.arange(len(nodes))):
        raise ValueError("nodes must be numbered 0 .. N-1, each node once")
    return nodes.set_index("node").sort_index()[cols]


def rank_routers(betweenness: pd.DataFrame, nodes: pd.DataFrame, sources: Sequence[int], targets: Sequence[int],
                 top: int = 20, residue_columns: Sequence[str] = RESIDUE_COLUMNS, eps: float = 1e-12) -> pd.DataFrame:
    """Rank the routers of a :func:`gcpaths.source_target_betweenness` table (rules in the module docstring).

    Parameters
    ----------
    betweenness
        Result of :func:`gcpaths.source_target_betweenness` (columns ``window``, ``node``, ``betweenness``; rows per
        window and ``window = -1`` rows with the run value), for the same nodes, sources and targets.
    nodes
        Node table: ``node`` (0 .. N-1) and the residue columns.
    sources, targets
        Node indices of the sources and targets; they are not ranked.
    top
        Keep every residue ranked <= top.
    residue_columns
        Columns of ``nodes`` that identify the residue, copied to the output.
    eps
        B values within eps count as equal.

    Returns
    -------
    pandas.DataFrame
        ``rank, node, <residue columns>, betweenness, n_windows_on_path, n_windows``, sorted by rank and node:
        ``betweenness`` is the run value of B, ``n_windows_on_path`` the number of windows in which the residue lies
        on at least one optimal path (B of the window > 0) and ``n_windows`` the number of windows K.
    """
    top = _top(top)
    eps = _validate.tolerance(eps, "eps", maximum=np.inf)
    residues = _residues(nodes, residue_columns)
    n = len(residues)
    S, T = _validate.endpoints(sources, targets, n)
    missing = [c for c in ("window", "node", "betweenness") if c not in betweenness.columns]
    if missing:
        raise ValueError(f"betweenness lacks columns {missing}")
    run = betweenness[betweenness["window"] == -1]
    if not np.array_equal(np.sort(run["node"].to_numpy()), np.arange(n)):
        raise ValueError(f"betweenness needs one run row (window = -1) for every node 0 .. {n - 1}")
    per_window = betweenness[betweenness["window"] >= 0]
    n_windows = int(per_window["window"].nunique())
    if n_windows == 0:
        raise ValueError("betweenness has no per-window rows")
    B = run.set_index("node")["betweenness"].sort_index().to_numpy(dtype=np.float64)
    on_path = (per_window[per_window["betweenness"] > 0].groupby("node").size()
               .reindex(np.arange(n), fill_value=0).to_numpy())
    endpoint = np.zeros(n, dtype=bool)
    endpoint[S] = True
    endpoint[T] = True
    cand = np.flatnonzero(~endpoint & np.isfinite(B) & (B > eps))
    b = B[cand]
    rank = 1 + b.size - np.searchsorted(np.sort(b), b + eps, side="right")     # 1 + candidates larger by > eps
    keep = rank <= top
    out = pd.DataFrame({"rank": rank[keep], "node": cand[keep]}).join(residues, on="node")
    out["betweenness"] = b[keep]
    out["n_windows_on_path"] = on_path[cand[keep]]
    out["n_windows"] = n_windows
    out = out.sort_values(["rank", "node"], ignore_index=True)
    out = out.astype({"rank": np.int64, "node": np.int64, "n_windows_on_path": np.int64, "n_windows": np.int64})
    return out[["rank", "node", *residues.columns, *VALUE_COLUMNS]]


def top_routers(graphs: Union[gp.WindowGraph, Sequence[gp.WindowGraph]], sources: Sequence[int],
                targets: Sequence[int], nodes: pd.DataFrame, top: int = 20, length: str = "neg_ln_gc",
                tol: float = 1e-9, residue_columns: Sequence[str] = RESIDUE_COLUMNS, eps: float = 1e-12,
                paths: Optional[gp.OptimalPaths] = None) -> pd.DataFrame:
    """Source-target betweenness of the window graphs (:func:`gcpaths.source_target_betweenness`), ranked by
    :func:`rank_routers`.

    ``graphs, sources, targets, length, tol, paths`` are passed to :func:`gcpaths.source_target_betweenness`;
    ``nodes, top, residue_columns, eps`` to :func:`rank_routers`. The inputs are checked before any path is computed.
    """
    _top(top)
    _validate.tolerance(eps, "eps", maximum=np.inf)
    _residues(nodes, residue_columns)
    graphs = _validate.graph_list(graphs)
    if len(nodes) != graphs[0].n_nodes:
        raise ValueError(f"nodes has {len(nodes)} rows but the graphs have {graphs[0].n_nodes} nodes")
    B = gp.source_target_betweenness(graphs, sources, targets, length=length, tol=tol, paths=paths)
    return rank_routers(B, nodes, sources, targets, top=top, residue_columns=residue_columns, eps=eps)


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="rank_routers.py", description=__doc__.split("\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--edges", required=True, help="edge table: window, node_i, node_j, gc")
    p.add_argument("--nodes", required=True, help="node table: node (0..N-1) and the residue columns")
    p.add_argument("--endpoints", required=True, help="endpoint table: node, role [, group]")
    p.add_argument("--out", required=True, help="output directory")
    p.add_argument("--top", type=int, default=20, help="keep every residue ranked <= TOP; ties can add rows (default 20)")
    p.add_argument("--length", choices=list(gp.EDGE_LENGTHS), default="neg_ln_gc", help="edge length")
    p.add_argument("--tol", type=float, default=1e-9,
                   help="tie tolerance tau of the path lengths, as in the gcpaths commands (at most 1e-6)")
    p.add_argument("--eps", type=float, default=1e-12, help="betweenness values within EPS share a rank")
    p.add_argument("--residue-columns", default=",".join(RESIDUE_COLUMNS),
                   help="comma-separated columns of --nodes copied to the output (default segid,resid,resname)")
    p.add_argument("--overwrite", action="store_true", help="replace existing outputs")
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    created = now()
    columns = [c.strip() for c in args.residue_columns.split(",") if c.strip()]
    graphs, nodes, S, T, _ = _load(args)
    _top(args.top)
    _residues(nodes, columns)                          # before the output directory is created
    f_out, f_manifest = _outputs(args, [OUTPUT])
    routers = top_routers(graphs, S, T, nodes, top=args.top, length=args.length, tol=args.tol,
                          residue_columns=columns, eps=args.eps)
    write_table(routers, f_out)
    config = {"top": args.top, "length": args.length, "tol": args.tol, "eps": args.eps, "residue_columns": columns}
    script = Path(__file__).resolve()
    write_manifest(f_manifest, {
        "tool": "gcpaths", "version": gp.__version__, "command": "rank_routers",
        "script": {"path": str(script.relative_to(ROOT)), "sha256": sha256(script)},
        "config": config, "config_hash": config_hash(config),
        "inputs": {k: {"path": str(getattr(args, k)), "sha256": sha256(getattr(args, k))}
                   for k in ("edges", "nodes", "endpoints")},
        "outputs": {f_out.name: {"sha256": sha256(f_out)}},
        "results": {"n_rows": len(routers), "max_rank": int(routers["rank"].max()) if len(routers) else None},
        "environment": environment(), "created": created, "finished": now()})
    return 0


if __name__ == "__main__":
    sys.exit(main())
