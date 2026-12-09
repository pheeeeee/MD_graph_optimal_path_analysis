"""Run every gcpaths analysis on a small synthetic network.

Two "domains" (nodes 0-9 and 10-19) are linked by two bridges; sources sit in the first domain, targets in the
second. Run from a clone with ``python examples/toy_example.py`` (installing gcpaths is optional).
"""
import sys
from pathlib import Path

import numpy as np

try:
    import gcpaths as gp
except ImportError:                                   # not installed: use the source tree
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    import gcpaths as gp


def toy_graph(window, seed):
    rng = np.random.default_rng(seed)
    edges = set()
    for lo in (0, 10):                                # a ring with chords inside each domain
        for k in range(10):
            edges.add((lo + k, lo + (k + 1) % 10) if k < 9 else (lo, lo + 9))
            edges.add(tuple(sorted((lo + k, lo + (k + 3) % 10))))
    edges |= {(4, 14), (7, 17)}                       # two bridges between the domains
    edges = sorted(edges)
    i, j = np.array([e[0] for e in edges]), np.array([e[1] for e in edges])
    gc = rng.uniform(0.6, 0.95, len(edges))
    return gp.WindowGraph(20, i, j, gc, window=window)


def main():
    graphs = [toy_graph(w, seed=w) for w in range(3)]
    sources, targets = [0, 1, 2], [15, 16, 18, 19]
    paths = gp.optimal_paths(graphs, sources, targets)
    print("optimal paths (window 0):")
    print(paths.pairs[paths.pairs.window == 0][["source", "target", "length", "n_steps", "path"]].to_string(index=False))

    b = gp.source_target_betweenness(graphs, sources, targets, paths=paths)
    top = b[b.window == -1].sort_values("betweenness", ascending=False).head(5)
    print("\nnodes carrying most paths (mean over windows):")
    print(top[["node", "betweenness"]].to_string(index=False))

    test = gp.shuffle_test(graphs, sources, targets, n_shuffles=200, key="toy")
    run = test.residues[test.residues.window == -1].sort_values("B_obs", ascending=False).head(5)
    print("\nshuffle test (200 shuffles):")
    print(run[["node", "B_obs", "B_null_mean", "z", "p_high"]].to_string(index=False))

    ko = gp.router_knockout(graphs, sources, targets)
    print("\nknockout (mean extra length over windows):")
    print(ko.run.sort_values("mean_delta", ascending=False).head(5)[["node", "mean_delta", "n_disconnected"]]
          .to_string(index=False))

    domain = ["first"] * 10 + ["second"] * 10
    module = [""] * 10 + ["bridge-4"] * 5 + ["bridge-7"] * 5
    routes = gp.domain_routes(graphs, sources, targets, domain_of=domain, module_of=module, paths=paths)
    print("\nentry into the second domain (mean share over pairs and windows):")
    em = routes.entry_mean
    print(em[em.window == -1][["module", "mean_share"]].to_string(index=False))


if __name__ == "__main__":
    main()
