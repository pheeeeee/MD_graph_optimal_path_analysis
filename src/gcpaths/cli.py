"""Command-line interface: ``gcpaths {paths,betweenness,shuffle,knockout,routes} ...``.

Inputs (``.parquet``, ``.csv`` or ``.tsv``):

* ``--edges``: ``window, node_i, node_j, gc`` - one row per edge and window (node_i < node_j, 0 < gc < 1);
* ``--nodes``: ``node`` (0 .. N-1) plus, when needed, ``part`` (``shuffle --stratify``), ``domain`` and optionally
  ``module`` (``routes``);
* ``--endpoints``: ``node, role`` (``source`` or ``target``) and optionally ``group`` (a label for every target, or
  for none).

Every command writes its tables and a ``manifest.json`` (parameters, configuration hash, input and output SHA-256,
versions) to ``--out``.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List, Optional

import numpy as np

from . import __version__
from .betweenness import source_target_betweenness
from .domains import domain_routes
from .graph import edge_classes_by_part, graphs_from_edges
from .io import config_hash, environment, now, read_table, sha256, write_manifest, write_table
from .knockout import router_knockout
from .paths import optimal_paths
from .shuffle import shuffle_test


def _load(args):
    nodes = read_table(args.nodes)
    if "node" not in nodes.columns:
        raise SystemExit(f"{args.nodes}: needs a 'node' column")
    nodes = nodes.sort_values("node").reset_index(drop=True)
    n = len(nodes)
    if not np.array_equal(nodes["node"].to_numpy(), np.arange(n)):
        raise SystemExit(f"{args.nodes}: nodes must be numbered 0 .. N-1 without gaps")
    graphs = graphs_from_edges(read_table(args.edges), n)
    ends = read_table(args.endpoints)
    for c in ("node", "role"):
        if c not in ends.columns:
            raise SystemExit(f"{args.endpoints}: needs a '{c}' column")
    bad = set(ends["role"]) - {"source", "target"}
    if bad:
        raise SystemExit(f"{args.endpoints}: unknown roles {sorted(bad)}")
    src = ends[ends["role"] == "source"]
    tgt = ends[ends["role"] == "target"]
    groups = None
    if "group" in ends.columns:
        label = tgt["group"]
        empty = label.isna() | (label.astype(str).str.strip() == "")
        if empty.any() and not empty.all():
            raise SystemExit(f"{args.endpoints}: targets without a group: nodes {tgt.loc[empty, 'node'].tolist()}")
        if not empty.any():
            groups = label.astype(str).tolist()
    return graphs, nodes, src["node"].to_numpy(), tgt["node"].to_numpy(), groups


def _outputs(args, names: List[str]) -> List[Path]:
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    paths = [out / x for x in names] + [out / "manifest.json"]
    existing = [p for p in paths if p.exists()]
    if existing and not args.overwrite:
        raise SystemExit(f"outputs exist (use --overwrite): {', '.join(str(p) for p in existing)}")
    return paths


def _finish(args, command: str, config: dict, files: List[Path], created: str,
            results: Optional[dict] = None) -> None:
    write_manifest(Path(args.out) / "manifest.json", {
        "tool": "gcpaths", "version": __version__, "command": command, "config": config,
        "config_hash": config_hash(config),
        "inputs": {k: {"path": str(getattr(args, k)), "sha256": sha256(getattr(args, k))}
                   for k in ("edges", "nodes", "endpoints")},
        "outputs": {p.name: {"sha256": sha256(p)} for p in files},
        "results": results or {},
        "environment": environment(), "created": created, "finished": now()})


def _cmd_paths(args) -> None:
    created = now()
    graphs, nodes, S, T, _ = _load(args)
    f_pairs, f_frac, _ = _outputs(args, ["optimal_paths.parquet", "path_fractions.parquet"])
    res = optimal_paths(graphs, S, T, length=args.length, tol=args.tol, seed=args.seed)
    write_table(res.pairs, f_pairs)
    write_table(res.fractions, f_frac)
    _finish(args, "paths", {"length": args.length, "tol": args.tol, "seed": args.seed}, [f_pairs, f_frac], created)


def _cmd_betweenness(args) -> None:
    created = now()
    graphs, nodes, S, T, _ = _load(args)
    (f_b, _) = _outputs(args, ["betweenness.parquet"])
    res = source_target_betweenness(graphs, S, T, length=args.length, tol=args.tol, seed=args.seed)
    write_table(res, f_b)
    _finish(args, "betweenness", {"length": args.length, "tol": args.tol, "seed": args.seed}, [f_b], created)


def _cmd_shuffle(args) -> None:
    created = now()
    graphs, nodes, S, T, _ = _load(args)
    f_res, f_pairs, f_npz, _ = _outputs(args, ["shuffle_residues.parquet", "shuffle_pairs.parquet",
                                               "shuffle_null.npz"])
    classes = None
    if args.stratify:
        if "part" not in nodes.columns:
            raise SystemExit("--stratify needs a 'part' column in --nodes")
        classes = [edge_classes_by_part(g, nodes["part"].to_numpy()) for g in graphs]
    res = shuffle_test(graphs, S, T, n_shuffles=args.n_shuffles, seed=args.seed, key=args.key, edge_classes=classes,
                       tol=args.tol, eps=args.eps, check_exact=args.check_exact)
    write_table(res.residues, f_res)
    write_table(res.pairs, f_pairs)
    np.savez_compressed(f_npz, C_obs=res.C_obs, C_null=res.C_null, D_obs=res.D_obs, D_null=res.D_null,
                        n_pairs=res.n_pairs, sources=res.sources, targets=res.targets,
                        windows=np.array(res.windows, dtype=np.int64))
    _finish(args, "shuffle", {"n_shuffles": args.n_shuffles, "seed": args.seed, "key": args.key,
                              "stratify": bool(args.stratify), "tol": args.tol, "eps": args.eps,
                              "check_exact": args.check_exact},
            [f_res, f_pairs, f_npz], created, results={"n_exact": res.n_exact})


def _cmd_knockout(args) -> None:
    created = now()
    graphs, nodes, S, T, groups = _load(args)
    names = ["knockout_windows.parquet", "knockout_run.parquet"] + (["knockout_pairs.parquet"] if args.keep_pairs
                                                                     else [])
    files = _outputs(args, names)[:-1]
    res = router_knockout(graphs, S, T, target_groups=groups, length=args.length, tol=args.tol,
                          keep_pairs=args.keep_pairs)
    write_table(res.windows, files[0])
    write_table(res.run, files[1])
    if args.keep_pairs:
        write_table(res.pairs, files[2])
    _finish(args, "knockout", {"length": args.length, "tol": args.tol, "keep_pairs": bool(args.keep_pairs)},
            files, created)


def _cmd_routes(args) -> None:
    created = now()
    graphs, nodes, S, T, groups = _load(args)
    if "domain" not in nodes.columns:
        raise SystemExit("routes needs a 'domain' column in --nodes")
    has_module = "module" in nodes.columns
    names = ["routes.parquet", "route_shares.parquet", "occupancy.parquet", "occupancy_mean.parquet"] + (
        ["entry.parquet", "entry_mean.parquet"] if has_module else [])
    files = _outputs(args, names)[:-1]
    module = nodes["module"].tolist() if has_module else None
    res = domain_routes(graphs, S, T, domain_of=nodes["domain"].tolist(), module_of=module, target_groups=groups,
                        length=args.length, tol=args.tol, seed=args.seed, sep=args.sep)
    tables = [res.routes, res.route_shares, res.occupancy, res.occupancy_mean] + (
        [res.entry, res.entry_mean] if has_module else [])
    for df, f in zip(tables, files):
        write_table(df, f)
    _finish(args, "routes", {"length": args.length, "tol": args.tol, "seed": args.seed, "sep": args.sep,
                             "entry": has_module}, files, created)


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="gcpaths", description=__doc__.split("\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", action="version", version=f"gcpaths {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    def common(sp, length=True, seed=True):
        sp.add_argument("--edges", required=True, help="edge table: window, node_i, node_j, gc")
        sp.add_argument("--nodes", required=True, help="node table: node (0..N-1) [, part, domain, module]")
        sp.add_argument("--endpoints", required=True, help="endpoint table: node, role [, group]")
        sp.add_argument("--out", required=True, help="output directory")
        sp.add_argument("--tol", type=float, default=1e-9,
                        help="tie tolerance tau: lengths within tau * max(1, D) count as equal, D being the largest "
                             "source-target distance of the window graph (at most 1e-6)")
        sp.add_argument("--overwrite", action="store_true", help="replace existing outputs")
        if length:
            sp.add_argument("--length", choices=["neg_ln_gc", "unit"], default="neg_ln_gc", help="edge length")
        if seed:
            sp.add_argument("--seed", type=int, default=0, help="random seed")
        return sp

    common(sub.add_parser("paths", help="optimal path of every source-target pair")).set_defaults(func=_cmd_paths)
    common(sub.add_parser("betweenness", help="source-target betweenness")).set_defaults(func=_cmd_betweenness)
    sp = common(sub.add_parser("shuffle", help="plain or stratified shuffle test"), length=False)
    sp.add_argument("--n-shuffles", type=int, default=1000)
    sp.add_argument("--key", required=True, help="name of the run, mixed into the shuffle seeds (e.g. the input name)")
    sp.add_argument("--stratify", action="store_true", help="shuffle within inter-/intra-part edge classes")
    sp.add_argument("--eps", type=float, default=1e-12, help="tolerance when comparing betweenness values")
    sp.add_argument("--check-exact", type=int, default=0, help="recount the first N shuffles exactly")
    sp.set_defaults(func=_cmd_shuffle)
    sp = common(sub.add_parser("knockout", help="router knockout"), seed=False)
    sp.add_argument("--keep-pairs", action="store_true", help="also write per-pair values")
    sp.set_defaults(func=_cmd_knockout)
    sp = common(sub.add_parser("routes", help="domain-level routes"))
    sp.add_argument("--sep", default=" > ", help="separator of domains in route strings")
    sp.set_defaults(func=_cmd_routes)
    return p


def main(argv: Optional[List[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    args.func(args)
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
