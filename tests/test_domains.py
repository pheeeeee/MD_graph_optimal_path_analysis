from collections import Counter

import numpy as np
import pytest
from conftest import endpoints, random_graph

import gcpaths as gp
from gcpaths import checks


def test_merge_route():
    assert gp.merge_route(["A", "A", "B", "B", "A", "C"]) == ("A", "B", "A", "C")
    assert gp.merge_route([]) == ()


def test_diamond_routes_and_occupancy(diamond):
    dom = ["S", "L", "R", "T", "X", "X", "X"]
    res = gp.domain_routes(diamond, [0], [3], domain_of=dom, length="unit")
    assert res.routes.iloc[0].route in ("S > L > T", "S > R > T")
    occ = res.occupancy.set_index("domain")["occupancy"].to_dict()
    assert occ == {"L": 0.5, "R": 0.5, "S": 1.0, "T": 1.0}


@pytest.mark.parametrize("seed", range(5))
def test_entry_shares_match_enumeration(seed):
    n = 24
    g = random_graph(n, 0.15, seed)
    rng = np.random.default_rng(seed)
    module = np.array([""] * n, dtype=object)
    region_nodes = rng.choice(n, 10, replace=False)
    module[region_nodes] = rng.choice(["m1", "m2", "m3"], 10)
    targets = region_nodes[:3]
    sources = np.array([v for v in rng.permutation(n) if module[v] == ""][:3])
    dom = [f"d{v % 4}" for v in range(n)]
    res = gp.domain_routes(g, sources, targets, domain_of=dom, module_of=module.tolist(), length="unit")
    for s in sources:
        for t in targets:
            allp = checks.all_shortest_paths(g, int(s), int(t), "unit")
            first = Counter(next(module[v] for v in p if module[v]) for p in allp)
            got = res.entry[(res.entry.source == s) & (res.entry.target == t)].set_index("module")["share"]
            assert set(got.index) == set(module[region_nodes])           # one row per module present
            for m in got.index:
                assert got[m] == pytest.approx(first.get(m, 0) / len(allp), abs=1e-12)
            assert got.sum() == pytest.approx(1.0, abs=1e-12)


def test_shares_and_means():
    gs = [random_graph(20, 0.12, s, window=w) for s, w in ((1, 0), (2, 1))]
    S, T = endpoints(20, 3, 4, 3)
    dom = [f"d{v % 3}" for v in range(20)]
    res = gp.domain_routes(gs, S, T, domain_of=dom, target_groups=["x", "x", "y", "y"])
    sh = res.route_shares[res.route_shares.window >= 0]
    for (w, grp), sub in sh.groupby(["window", "group"]):
        assert sub.share.sum() == pytest.approx(1.0, abs=1e-12)
    om = res.occupancy_mean
    for w in (0, 1):
        sub = res.occupancy[res.occupancy.window == w]
        expect = sub.groupby("domain")["occupancy"].sum() / (len(S) * len(T))
        got = om[(om.window == w) & (om.group == "all")].set_index("domain")["mean_occupancy"]
        assert got.to_dict() == pytest.approx(expect.to_dict(), abs=1e-12)
    run = om[(om.window == -1) & (om.group == "all")].set_index("domain")["mean_occupancy"]
    per = om[(om.window >= 0) & (om.group == "all")].groupby("domain")["mean_occupancy"].mean()
    assert run.to_dict() == pytest.approx(per.to_dict(), abs=1e-12)


def test_domain_validation(diamond):
    with pytest.raises(ValueError):
        gp.domain_routes(diamond, [0], [3], domain_of=["a"] * 6)
    with pytest.raises(ValueError):
        gp.domain_routes(diamond, [0], [3], domain_of=["a > b"] + ["a"] * 6)
    with pytest.raises(ValueError):
        gp.domain_routes(diamond, [0], [3], domain_of=["a"] * 7, module_of=["m"] + [None] * 6)   # source in region
    with pytest.raises(ValueError, match="targets must lie in the entry region"):
        gp.domain_routes(diamond, [0], [3], domain_of=["a"] * 7, module_of=[None, "m", "m", None, None, None, None])
    with pytest.raises(ValueError):
        gp.domain_routes(diamond, [0], [3], domain_of=["a", None, "a", "a", "a", "a", "a"])
    p = gp.optimal_paths(diamond, [0], [3])
    other = gp.WindowGraph(7, i=[0, 0, 1, 2], j=[1, 2, 3, 3], gc=[0.8] * 4)   # same window, one edge fewer
    with pytest.raises(ValueError, match="different graphs"):
        gp.domain_routes(other, [0], [3], domain_of=["a"] * 7, paths=p)
