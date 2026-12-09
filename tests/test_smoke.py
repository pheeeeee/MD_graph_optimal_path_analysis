"""Smoke test: every analysis runs end to end on a small graph (a few seconds)."""
import numpy as np
from conftest import endpoints, random_graph

import gcpaths as gp


def test_all_analyses_run():
    gs = [random_graph(30, 0.1, s, window=w) for s, w in ((1, 0), (2, 1))]
    S, T = endpoints(30, 3, 4, 0)
    p = gp.optimal_paths(gs, S, T)
    assert p.pairs.reachable.all() and len(p.pairs) == 2 * 3 * 4
    b = gp.source_target_betweenness(gs, S, T, paths=p)
    assert np.isfinite(b[b.window == -1].betweenness.to_numpy()[np.isin(np.arange(30), np.r_[S, T], invert=True)]).all()
    s = gp.shuffle_test(gs, S, T, n_shuffles=5, key="smoke")
    assert s.C_null.shape == (2, 5, 30)
    k = gp.router_knockout(gs, S, T, target_groups=["a", "a", "b", "b"])
    assert len(k.run) > 0
    d = gp.domain_routes(gs, S, T, domain_of=[f"d{v % 3}" for v in range(30)], paths=p)
    assert len(d.routes) == len(p.pairs)
