import numpy as np
import pytest
from conftest import endpoints, random_graph

import gcpaths as gp
from gcpaths import checks


@pytest.mark.parametrize("seed", range(4))
@pytest.mark.parametrize("gc_values", [None, [0.5, 0.25]])
def test_knockout_against_brute_force(seed, gc_values):
    g = random_graph(18, 0.15, seed, gc_values=gc_values)
    S, T = endpoints(18, 2, 4, seed + 3)
    groups = ["a", "a", "b", "b"]
    res = gp.router_knockout(g, S, T, target_groups=groups, keep_pairs=True)
    paths = gp.optimal_paths(g, S, T)
    frac = {(int(s), int(t), int(v)): f for s, t, v, f in
            zip(paths.fractions.source, paths.fractions.target, paths.fractions.node, paths.fractions.fraction)}
    d0 = paths.pairs.set_index(["source", "target"])["length"]
    removed = set(res.pairs.node)
    on_some_path = {int(v) for (s, t, v) in frac if v not in (s, t)}
    assert removed == on_some_path - set(S.tolist()) - set(T.tolist())
    for x in removed:
        keep = (g.i != x) & (g.j != x)
        h = gp.WindowGraph(g.n_nodes, g.i[keep], g.j[keep], g.gc[keep], g.window)
        for s in S:
            ref = checks.distances(h, int(s))
            for t in T:
                r = res.pairs[(res.pairs.node == x) & (res.pairs.source == s) & (res.pairs.target == t)].iloc[0]
                if int(t) not in ref:
                    assert r.disconnected and np.isnan(r.delta)
                    continue
                delta = ref[int(t)] - d0[(s, t)]
                expect = 0.0 if abs(delta) <= paths.tie_tol[0] else delta
                assert not r.disconnected and r.delta == pytest.approx(expect, abs=1e-12) and r.delta >= 0
                assert (r.delta > 0) == (frac.get((int(s), int(t), x), 0.0) == 1.0)   # Delta > 0 iff on every path
    w = res.windows
    for (x, grp), sub in res.pairs.assign(group=lambda d: d.target.map(dict(zip(T.tolist(), groups)))).groupby(
            ["node", "group"]):
        row = w[(w.node == x) & (w.group == grp)].iloc[0]
        kept = sub[~sub.disconnected]
        assert row.n_pairs == len(kept) and row.n_disconnected == sub.disconnected.sum()
        assert row.mean_delta == pytest.approx(kept.delta.mean() if len(kept) else np.nan, nan_ok=True)
    assert set(w.group) == {"a", "b", "all"}


def test_cut_vertex_disconnects():
    g = gp.WindowGraph(3, i=[0, 1], j=[1, 2], gc=[0.5, 0.5])
    res = gp.router_knockout(g, [0], [2])
    row = res.windows.iloc[0]
    assert row.node == 1 and row.n_disconnected == 1 and row.n_pairs == 0 and np.isnan(row.mean_delta)
    run = res.run.iloc[0]
    assert run.n_disconnected == 1 and run.mean_disconnected == 1.0
    assert np.isnan(run.mean_delta) and run.n_windows_delta == 0


def test_run_level_zero_when_not_on_path():
    # window 0: path 0-1-3 (strong) beats 0-2-3; window 1: the opposite
    g0 = gp.WindowGraph(4, i=[0, 1, 0, 2], j=[1, 3, 2, 3], gc=[0.9, 0.9, 0.2, 0.2], window=0)
    g1 = gp.WindowGraph(4, i=[0, 1, 0, 2], j=[1, 3, 2, 3], gc=[0.2, 0.2, 0.9, 0.9], window=1)
    res = gp.router_knockout([g0, g1], [0], [3])
    run = res.run.set_index("node")
    d_strong, d_weak = -2 * np.log(0.9), -2 * np.log(0.2)
    for x in (1, 2):
        assert run.loc[x, "n_windows_on_path"] == 1 and run.loc[x, "n_windows_delta"] == 2
        assert run.loc[x, "mean_delta"] == pytest.approx((d_weak - d_strong) / 2)
        assert run.loc[x, "mean_disconnected"] == 0.0 and run.loc[x, "n_disconnected"] == 0


def test_run_values_when_a_node_disconnects_a_group():
    # target 3 (group a) is reached through 1-2-3 only in window 0, and also through 1-3 in window 1;
    # target 5 (group b) through 0-4-5 (strong) or 0-6-5
    i, j, gc = [0, 1, 2, 0, 4, 0, 5], [1, 2, 3, 4, 5, 6, 6], [.9, .9, .9, .8, .8, .7, .7]
    g0 = gp.WindowGraph(7, i=i, j=j, gc=gc, window=0)
    g1 = gp.WindowGraph(7, i=i + [1], j=j + [3], gc=gc + [.5], window=1)
    run = gp.router_knockout([g0, g1], [0], [3, 5], target_groups=["a", "b"]).run.set_index(["node", "group"])
    one, two = run.loc[(1, "a")], run.loc[(2, "a")]
    assert np.isnan(one.mean_delta) and one.n_windows_delta == 0        # node 1 cuts target 3 off in both windows
    assert one.mean_disconnected == 1.0 and one.n_disconnected == 2
    detour = (-np.log(0.9) - np.log(0.5)) - (-3 * np.log(0.9))          # 0-1-3 instead of 0-1-2-3
    assert two.n_windows_delta == 1 and two.mean_delta == pytest.approx(detour)   # window 0 is left out
    assert two.mean_disconnected == 0.5 and two.n_disconnected == 1
    assert run.loc[(4, "b"), "mean_delta"] == pytest.approx(-2 * np.log(0.7) + 2 * np.log(0.8))
    assert run.loc[(1, "all"), "mean_delta"] == 0.0 and run.loc[(1, "all"), "mean_disconnected"] == 1.0


def test_reserved_group_label(diamond):
    with pytest.raises(ValueError):
        gp.router_knockout(diamond, [0], [3], target_groups=["all"])
    with pytest.raises(ValueError):
        gp.router_knockout(diamond, [0], [3, 4], target_groups=["a"])
