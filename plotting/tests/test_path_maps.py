"""Path maps: edge usage against path enumeration (NetworkX, brute force), the projection, mean positions, the drawn
marks and the command line."""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from matplotlib.collections import LineCollection, PathCollection
from matplotlib.figure import Figure

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # path_maps.py (it puts ../src on the path)

import path_maps as pm  # noqa: E402
import gcpaths as gp  # noqa: E402
import networkx as nx  # noqa: E402
from gcpaths import checks  # noqa: E402
from gcpaths.io import sha256  # noqa: E402


def random_graph(n, p, seed, window=0, gc_values=None):
    """Connected random graph: a random spanning tree plus each other pair with probability p; gc in (0.05, 0.95),
    or drawn from ``gc_values`` (to create equally long paths)."""
    rng = np.random.default_rng(seed)
    edges = set()
    order = rng.permutation(n)
    for k in range(1, n):
        a, b = int(order[k]), int(order[rng.integers(0, k)])
        edges.add((min(a, b), max(a, b)))
    for a in range(n):
        for b in range(a + 1, n):
            if rng.random() < p:
                edges.add((a, b))
    edges = sorted(edges)
    i = np.array([e[0] for e in edges])
    j = np.array([e[1] for e in edges])
    gc = rng.uniform(0.05, 0.95, len(edges)) if gc_values is None else rng.choice(gc_values, len(edges))
    return gp.WindowGraph(n, i, j, gc, window)


def usage_by_enumeration(graphs, S, T, length, brute=False):
    """Edge usage from every shortest path of every pair (each of k tied paths counts 1/k): NetworkX, or brute force
    over all simple paths within the tie tolerance (small graphs)."""
    total, n_reach = {}, 0
    for g in graphs:
        L = g.lengths(length)
        atol = gp.optimal_paths(g, S, T, length=length).tie_tol[0]
        G = checks.to_networkx(g, L)
        for s in S:
            for t in T:
                if not nx.has_path(G, int(s), int(t)):
                    continue
                n_reach += 1
                paths = (checks.simple_paths_within(g, int(s), int(t), L, atol) if brute else
                         [list(p) for p in nx.all_shortest_paths(G, int(s), int(t),
                                                                 weight=None if length == "unit" else "w")])
                for p in paths:
                    for u, v in zip(p[:-1], p[1:]):
                        e = (min(u, v), max(u, v))
                        total[e] = total.get(e, 0.0) + 1 / len(paths)
    return total, n_reach


def assert_usage(got, want, n_reach):
    assert set(zip(got.node_i.tolist(), got.node_j.tolist())) == set(want)
    assert max(abs(x - want[(i, j)]) for i, j, x in zip(got.node_i, got.node_j, got.n_paths)) <= 1e-12
    assert np.abs(got.share.to_numpy() - got.n_paths.to_numpy() / n_reach).max() <= 1e-15
    assert got.share.is_monotonic_decreasing and list(got.columns) == pm.USAGE_COLUMNS


@pytest.mark.parametrize("seed", range(4))
@pytest.mark.parametrize("length", ["neg_ln_gc", "unit"])
def test_edge_usage_matches_networkx(seed, length):
    graphs = [random_graph(25, 0.1, 10 * seed + w, window=w) for w in range(2)]
    S, T = [0, 1, 2], [21, 22, 23, 24]
    assert_usage(pm.edge_usage(graphs, S, T, length=length), *usage_by_enumeration(graphs, S, T, length))


@pytest.mark.parametrize("seed", range(6))
def test_edge_usage_with_weighted_ties_matches_brute_force(seed):
    graphs = [random_graph(9, 0.35, seed, gc_values=[0.5, 0.8])]
    S, T = [0], [7, 8]
    got = pm.edge_usage(graphs, S, T)
    assert_usage(got, *usage_by_enumeration(graphs, S, T, "neg_ln_gc", brute=True))


def test_edge_usage_counts_representative_steps_and_node_fractions():
    graphs = [random_graph(30, 0.08, s, window=w) for s, w in ((7, 0), (8, 1))]
    S, T = [0, 1], [27, 28, 29]
    paths = gp.optimal_paths(graphs, S, T)
    assert (paths.pairs.n_shortest_paths == 1).all()          # unique optimal paths: usage counts their steps
    steps = Counter((min(u, v), max(u, v)) for p in paths.pairs.path for u, v in zip(p[:-1], p[1:]))
    got = pm.edge_usage(graphs, S, T)
    assert dict(zip(zip(got.node_i.tolist(), got.node_j.tolist()), got.n_paths.tolist())) == {
        k: float(c) for k, c in steps.items()}
    # hop graph (ties): every step enters one node other than the source, so the total usage is the sum of the
    # path fractions of the nodes other than the sources
    hop = pm.edge_usage(graphs, S, T, length="unit")
    fr = gp.optimal_paths(graphs, S, T, length="unit").fractions
    assert abs(hop.n_paths.sum() - fr[fr.node != fr.source].fraction.sum()) <= 1e-9


def test_contact_edges_keep_edges_of_enough_windows():
    g0 = gp.WindowGraph(4, i=[0, 1, 2], j=[1, 2, 3], gc=[0.5] * 3, window=0)
    g1 = gp.WindowGraph(4, i=[0, 1], j=[1, 3], gc=[0.5] * 2, window=1)
    assert pm.contact_edges([g0, g1]).values.tolist() == [[0, 1], [1, 2], [1, 3], [2, 3]]
    assert pm.contact_edges([g0, g1], 1.0).values.tolist() == [[0, 1]]


def test_view_axes_and_projection():
    rng = np.random.default_rng(0)
    P = rng.normal(size=(50, 3)) * [10.0, 2.0, 1.0] + [5.0, -3.0, 7.0]
    r, u = pm.view_axes(P, up=[0, 0, 2], right=[1, 0.3, 0.5])
    assert np.allclose(u, [0, 0, 1]) and np.allclose(r, np.array([1, 0.3, 0]) / np.hypot(1, 0.3))
    xy = pm.project(P, r, u)
    assert np.allclose(xy[:, 1], P[:, 2] - P[:, 2].mean())
    assert np.allclose(xy[:, 0], (P - P.mean(axis=0)) @ r)
    r, u = pm.view_axes(P, up=[0, 0, 1])                     # right = largest spread perpendicular to up (x here)
    assert abs(r[0]) > 0.99 and r[np.argmax(np.abs(r))] > 0
    S, T = [3, 8, 11], [0, 20, 40]                            # default up: from the targets to the sources
    r, u = pm.view_axes(P, sources=S, targets=T)
    xy = pm.project(P, r, u)
    assert xy[S, 1].mean() > xy[T, 1].mean() and abs(r @ u) < 1e-12 and np.isclose(np.linalg.norm(r), 1.0)
    with pytest.raises(ValueError, match="parallel"):
        pm.view_axes(P, up=[0, 0, 1], right=[0, 0, -3])
    with pytest.raises(ValueError, match="zero"):
        pm.view_axes(P, up=[0, 0, 0])


def test_chain_axis():
    P = np.array([[0, 0, 0], [2, 0, 0], [10, 0, 0], [12, 0, 0], [0, 5, 0], [0, 7, 0]], dtype=float)
    segid = ["C", "C", "D", "D", "E", "E"]
    v = pm.chain_axis(P, segid, targets=[1, 3, 5], target_groups=["g", "h", "k"], from_groups=["g"], to_groups=["h"])
    assert np.allclose(v, [10, 0, 0])                         # chain D centroid (11, 0, 0) - chain C (1, 0, 0)
    with pytest.raises(ValueError, match="no target"):
        pm.chain_axis(P, segid, [1], ["g"], ["x"], ["g"])


def toy_universe(n_frames=5, seed=0):
    """Six CA atoms (chains A and B, resid 1-3), frames = random rigid motions of frame 0."""
    mda = pytest.importorskip("MDAnalysis")
    from MDAnalysis.coordinates.memory import MemoryReader
    from scipy.spatial.transform import Rotation
    rng = np.random.default_rng(seed)
    X0 = rng.normal(size=(6, 3)) * 5
    coords = np.array([X0 @ R.T + rng.normal(size=3) * 3 for R in Rotation.random(n_frames, random_state=seed)
                       .as_matrix()], dtype=np.float32)
    coords[0] = X0
    u = mda.Universe.empty(6, n_residues=6, n_segments=2, atom_resindex=np.arange(6),
                           residue_segindex=[0, 0, 0, 1, 1, 1], trajectory=True)
    u.add_TopologyAttr("name", ["CA"] * 6)
    u.add_TopologyAttr("resname", ["ALA"] * 6)
    u.add_TopologyAttr("resid", [1, 2, 3, 1, 2, 3])
    u.add_TopologyAttr("segid", ["A", "B"])
    u.load_new(coords, format=MemoryReader)
    return u, X0, coords


@pytest.mark.filterwarnings("ignore::UserWarning")
def test_mean_positions():
    u, X0, coords = toy_universe()
    order = [3, 0, 4, 1, 5, 2]                                # node k is atom order[k]
    segid, resid = np.array(["A"] * 3 + ["B"] * 3), np.array([1, 2, 3, 1, 2, 3])
    nodes = pd.DataFrame({"node": np.arange(6), "segid": segid[order], "resid": resid[order]})
    xyz = ["x", "y", "z"]
    plain = pm.mean_positions(u, None, nodes, align=False)
    assert np.allclose(plain[xyz].to_numpy(), coords.mean(axis=0)[order], atol=1e-4)
    fitted = pm.mean_positions(u, None, nodes)                # rigid copies of frame 0: the aligned mean is frame 0
    assert np.allclose(fitted[xyz].to_numpy(), X0[order], atol=1e-3)
    some = pm.mean_positions(u, None, nodes, start=1, stop=4, step=2, align=False)
    assert np.allclose(some[xyz].to_numpy(), coords[1:4:2].mean(axis=0)[order], atol=1e-4)
    with pytest.raises(ValueError, match="no atom"):
        pm.mean_positions(u, None, nodes.assign(resid=nodes.resid + 10))
    with pytest.raises(ValueError, match="no frame"):
        pm.mean_positions(u, None, nodes, start=10)
    with pytest.raises(ValueError, match="Universe"):
        pm.mean_positions(u, "traj.xtc", nodes)


def test_label_colors():
    assert pm.label_colors(["CD3", "TCR", "", "CD3"]) == {"TCR": pm.PART_COLORS["TCR"], "CD3": pm.PART_COLORS["CD3"]}
    assert pm.label_colors(["b", "a", "c"]) == dict(zip("abc", pm.SLOT_COLORS))
    with pytest.raises(ValueError, match="give their colors"):
        pm.label_colors(list("abcd"))
    assert pm.label_colors(list("abcd"), {k: "#000000" for k in "abcde"}) == {k: "#000000" for k in "abcd"}
    with pytest.raises(ValueError, match="no color"):
        pm.label_colors(["a", "b"], {"a": "#000000"})
    assert pm.label_colors(None) == {}


def toy_run(seed=3):
    graphs = [random_graph(30, 0.1, seed + w, window=w) for w in range(2)]
    S, T = [0, 1, 2], [27, 28, 29]
    rng = np.random.default_rng(seed)
    pos = pd.DataFrame({"node": np.arange(30), "x": rng.normal(size=30), "y": rng.normal(size=30),
                        "z": np.linspace(10, -10, 30)})
    nodes = pd.DataFrame({"node": np.arange(30), "region": np.where(np.arange(30) < 15, "TCR", "CD3"), "segid": "A",
                          "resid": 101 + np.arange(30), "resname": "ARG"})
    return graphs, S, T, pos, nodes


def toy_panel(seed=3):
    graphs, S, T, pos, nodes = toy_run(seed)
    return pm.make_panel(graphs, S, T, pos, labels=nodes.region, up=[0, 0, 1], right=[1, 0, 0], title="toy")


def toy_routers(graphs, S, T, n=5):
    B = gp.source_target_betweenness(graphs, S, T)
    run = B[(B.window == -1) & ~B.node.isin(S + T) & (B.betweenness > 0)].nlargest(n, "betweenness")
    return run.assign(rank=run.betweenness.rank(method="min", ascending=False).astype(int), segid="A",
                      resid=101 + run.node, resname="ARG")


def test_path_usage_drawing():
    graphs, S, T, pos, nodes = toy_run()
    panel = toy_panel()
    assert np.allclose(panel.xy, np.c_[pos.x - pos.x.mean(), pos.z - pos.z.mean()])
    ax = Figure().subplots()
    pm.draw_path_usage(ax, panel)
    lines = [c for c in ax.collections if isinstance(c, LineCollection)]
    assert len(lines) == 2 and len(lines[0].get_segments()) == len(panel.contacts)
    u = panel.usage.sort_values("share", kind="stable")
    assert np.allclose(lines[1].get_linewidths(), np.maximum(pm.LW_FULL * u.share.to_numpy(), pm.LW_MIN))
    seg = np.array(lines[1].get_segments())                     # each segment joins the two ends of its edge
    assert np.allclose(seg[:, 0], panel.xy[u.node_i]) and np.allclose(seg[:, 1], panel.xy[u.node_j])
    dots = [c for c in ax.collections if isinstance(c, PathCollection)]
    assert np.allclose(dots[-1].get_offsets(), panel.xy[S]) and np.allclose(dots[-2].get_offsets(), panel.xy[T])


def test_router_map_drawing():
    graphs, S, T, pos, nodes = toy_run()
    panel, routers = toy_panel(), toy_routers(graphs, S, T)
    ax = Figure().subplots()
    pm.draw_router_map(ax, panel, routers, label_top=2)
    r = routers.sort_values("betweenness", kind="stable")
    circles = [c for c in ax.collections if isinstance(c, PathCollection)][-1]
    assert np.allclose(circles.get_sizes(), 8 + 55 * r.betweenness.to_numpy())
    assert np.allclose(circles.get_offsets(), panel.xy[r.node])
    assert sorted(t.get_text() for t in ax.texts) == sorted(f"A:R{101 + v}" for v in r[r["rank"] <= 2].node)
    faded = [c for c in ax.collections if isinstance(c, LineCollection)][1]
    u = panel.usage.sort_values("share", kind="stable")
    assert np.allclose(faded.get_linewidths(), 0.8 * np.maximum(pm.LW_FULL * u.share.to_numpy(), pm.LW_MIN))
    with pytest.raises(ValueError, match="betweenness"):
        pm.draw_router_map(Figure().subplots(), panel, routers.drop(columns="betweenness"))
    with pytest.raises(ValueError, match="more than once"):
        pm.draw_router_map(Figure().subplots(), panel, pd.concat([routers, routers]))
    with pytest.raises(ValueError, match="rank"):
        pm.draw_router_map(Figure().subplots(), panel, routers.drop(columns="rank"), label_top=1)


def test_router_labels_do_not_overlap():
    # three tied routers almost on top of each other: their labels end up at least one line apart, the moved ones
    # with a leader line to their circle
    xy = np.array([[0.0, 0.0], [0.0, 0.05], [0.0, 0.1], [5.0, 5.0], [-5.0, -5.0]])
    panel = pm.Panel(xy=xy, contacts=pd.DataFrame({"node_i": [0], "node_j": [3]}),
                     usage=pd.DataFrame({"node_i": [0], "node_j": [3], "n_paths": [1.0], "share": [1.0]}),
                     sources=np.array([3]), targets=np.array([4]))
    routers = pd.DataFrame({"node": [0, 1, 2], "betweenness": 0.5, "rank": 1, "segid": "A", "resid": [1, 2, 3],
                            "resname": "GLY"})
    ax = Figure(figsize=(3, 3)).subplots()
    pm.draw_router_map(ax, panel, routers, label_top=1)
    pt = 72.0 / ax.figure.dpi
    y = sorted(ax.transData.transform(t.xy)[1] * pt + t.xyann[1] for t in ax.texts)
    assert len(y) == 3 and all(b - a >= 1.35 * 5.0 - 1e-6 for a, b in zip(y, y[1:]))
    assert sum(t.arrow_patch is not None for t in ax.texts) == 2


def test_map_figure_grid(tmp_path):
    panels = [toy_panel(seed) for seed in (3, 5, 7)]
    fig = pm.map_figure(panels, ncols=2, scale_bar=1.0)
    axes = fig.axes
    assert len(axes) == 4 and len(axes[3].collections) == 0       # 2 x 2 grid, the last cell empty
    assert all(ax.get_xlim() == axes[0].get_xlim() and ax.get_ylim() == axes[0].get_ylim() for ax in axes[:3])
    assert len(fig.legends) == 2 and any(t.get_text() == "1 Å" for t in axes[0].texts)
    fig.savefig(tmp_path / "maps.png", dpi=60)
    assert (tmp_path / "maps.png").stat().st_size > 0
    with pytest.raises(ValueError, match="router table"):
        pm.map_figure(panels, kind="routers")


def write_run(folder, seed, groups=False):
    graphs, S, T, pos, nodes = toy_run(seed)
    folder.mkdir()
    pd.concat([pd.DataFrame({"window": g.window, "node_i": g.i, "node_j": g.j, "gc": g.gc}) for g in graphs]).to_parquet(
        folder / "edges.parquet", index=False)
    if groups:                                                  # targets in two groups on chains C and D
        nodes = nodes.assign(segid=np.where(np.arange(30) < 27, "A", np.where(np.arange(30) < 29, "C", "D")))
    nodes.to_csv(folder / "nodes.csv", index=False)
    ends = pd.DataFrame({"node": S + T, "role": ["source"] * len(S) + ["target"] * len(T)})
    if groups:
        ends["group"] = ["", "", "", "a", "a", "b"]
    ends.to_csv(folder / "endpoints.csv", index=False)
    pos.to_csv(folder / "positions.csv", index=False)
    return graphs, S, T


def test_command_line_paths(tmp_path):
    graphs, S, T = write_run(tmp_path / "run", 3, groups=True)
    d, out = tmp_path / "run", tmp_path / "maps"
    args = ["paths", "--edges", str(d / "edges.parquet"), "--nodes", str(d / "nodes.csv"), "--endpoints",
            str(d / "endpoints.csv"), "--positions", str(d / "positions.csv"), "--title", "run", "--out", str(out),
            "--up", "0,0,1", "--right", "a>b", "--dpi", "60"]
    assert pm.main(args) == 0
    usage = pd.read_csv(out / "edge_usage.csv", float_precision="round_trip")
    pd.testing.assert_frame_equal(usage[pm.USAGE_COLUMNS], pm.edge_usage(graphs, S, T))
    assert (usage.resid_i == 101 + usage.node_i).all() and (usage.title == "run").all()
    man = json.loads((out / "path_usage.manifest.json").read_text())
    assert man["command"] == "path_maps paths" and man["config"]["right"] == "a>b"
    assert {k: man["outputs"][k]["sha256"] for k in man["outputs"]} == {
        k: sha256(out / k) for k in ("path_usage.png", "edge_usage.csv")}
    assert man["inputs"][0]["positions"]["sha256"] == sha256(d / "positions.csv")
    with pytest.raises(SystemExit):                             # earlier outputs are kept
        pm.main(args)
    with pytest.raises(SystemExit, match="positions"):
        pm.main(["paths", "--edges", str(d / "edges.parquet"), "--out", str(tmp_path / "x")])
    with pytest.raises(SystemExit, match="color-column"):
        pm.main(args + ["--overwrite", "--color-column", "chain"])


def test_command_line_routers_with_runs_table(tmp_path):
    for k, seed in enumerate((3, 5)):
        graphs, S, T = write_run(tmp_path / f"run{k}", seed)
        toy_routers(graphs, S, T).to_csv(tmp_path / f"run{k}" / "routers.csv", index=False)
    pd.DataFrame({"title": ["first", "second"], **{c: [f"run{k}/{f}" for k in range(2)] for c, f in (
        ("edges", "edges.parquet"), ("nodes", "nodes.csv"), ("endpoints", "endpoints.csv"),
        ("positions", "positions.csv"), ("routers", "routers.csv"))}}).to_csv(tmp_path / "runs.csv", index=False)
    out = tmp_path / "maps"
    for command in ("paths", "routers"):                          # both maps share one folder
        assert pm.main([command, "--runs", str(tmp_path / "runs.csv"), "--out", str(out), "--ncols", "2",
                        "--dpi", "60"] + (["--label-top", "2"] if command == "routers" else [])) == 0
    assert sorted(p.name for p in out.iterdir()) == ["edge_usage.csv", "path_usage.manifest.json", "path_usage.png",
                                                      "router_map.manifest.json", "router_map.png"]
    man = json.loads((out / "router_map.manifest.json").read_text())
    assert [r["title"] for r in man["inputs"]] == ["first", "second"] and man["results"]["n_panels"] == 2
    assert man["outputs"]["router_map.png"]["sha256"] == sha256(out / "router_map.png")
    assert man["inputs"][1]["routers"]["sha256"] == sha256(tmp_path / "run1" / "routers.csv")


@pytest.mark.filterwarnings("ignore::UserWarning")
@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_command_line_positions(tmp_path):
    mda = pytest.importorskip("MDAnalysis")
    u, X0, coords = toy_universe()
    u.atoms.write(str(tmp_path / "top.pdb"))
    with mda.Writer(str(tmp_path / "traj.dcd"), u.atoms.n_atoms) as w:
        for _ in u.trajectory:
            w.write(u.atoms)
    pd.DataFrame({"node": np.arange(6), "segid": ["A"] * 3 + ["B"] * 3, "resid": [1, 2, 3, 1, 2, 3]}).to_csv(
        tmp_path / "nodes.csv", index=False)
    out = tmp_path / "pos"
    assert pm.main(["positions", "--topology", str(tmp_path / "top.pdb"), "--trajectory", str(tmp_path / "traj.dcd"),
                    "--nodes", str(tmp_path / "nodes.csv"), "--out", str(out), "--no-align"]) == 0
    got = pd.read_csv(out / "positions.csv")
    assert list(got.columns) == pm.POSITION_COLUMNS
    assert np.allclose(got[["x", "y", "z"]].to_numpy(), coords.mean(axis=0), atol=1e-3)
    man = json.loads((out / "positions.manifest.json").read_text())
    assert man["config"]["align"] is False and man["outputs"]["positions.csv"]["sha256"] == sha256(out / "positions.csv")
