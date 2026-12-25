"""Tests for the 0.2.0 features."""

from __future__ import annotations

import json
from pathlib import Path

import networkx as nx
import pytest
import sympy as sp

from tuttepoly import (
    TutteCache,
    evaluate_at,
    from_graph6,
    from_sparse6,
    graph_from_json,
    graph_to_json,
    is_tutte_unique,
    jones_polynomial,
    matroid_tutte_polynomial,
    mirror_diagram,
    multivariate_tutte,
    polynomial_from_json,
    polynomial_to_json,
    random_cluster_partition,
    to_graph6,
    to_sparse6,
    tutte_equivalence_classes,
    tutte_equivalent_pairs,
    tutte_polynomial,
)
from tuttepoly.cli import main as cli_main
from tuttepoly.graph import from_networkx, graphs_isomorphic


SELECTORS = ["default", "auto", "minsdeg", "mindeg", "maxdeg", "vorder"]


def test_edge_selectors_agree_with_default():
    graphs = [nx.petersen_graph(), nx.path_graph(5), nx.complete_graph(4)]
    multi = nx.MultiGraph()
    multi.add_edge(0, 1)
    multi.add_edge(0, 1)
    multi.add_edge(1, 1)
    graphs.append(multi)
    for graph in graphs:
        baseline = tutte_polynomial(graph)
        for selector in SELECTORS:
            assert tutte_polynomial(graph, edge_selector=selector) == baseline

    seen = []

    def custom(graph):
        seen.append(True)
        for u, v in graph.edges:
            if u != v:
                return (u, v)
        return None

    assert tutte_polynomial(nx.complete_graph(4), edge_selector=custom) == tutte_polynomial(
        nx.complete_graph(4)
    )
    assert seen
    with pytest.raises(ValueError):
        tutte_polynomial(nx.cycle_graph(3), edge_selector="no-such-selector")


def test_atlas_selectors_and_point_evaluation():
    points = [(1, 1), (2, 0), (0, 2), (1, 2), (1, sp.Rational(1, 2))]
    checked = 0
    for graph in nx.graph_atlas_g():
        if graph.order() == 0 or graph.size() > 8:
            continue
        baseline = tutte_polynomial(graph)
        rank = tutte_polynomial(graph, algorithm="rank")
        assert baseline == rank
        assert tutte_polynomial(graph, edge_selector="minsdeg") == baseline
        for x_value, y_value in points:
            assert sp.simplify(
                evaluate_at(graph, x_value, y_value) - baseline.evaluate(x_value, y_value)
            ) == 0
        checked += 1
    assert checked > 50


def test_evaluate_at_special_graphs():
    graphs = [
        nx.complete_graph(3),
        nx.complete_graph(4),
        nx.cycle_graph(5),
        nx.petersen_graph(),
        nx.path_graph(4),
    ]
    loop = nx.MultiGraph()
    loop.add_edge(0, 0)
    parallel = nx.MultiGraph()
    parallel.add_edge(0, 1)
    parallel.add_edge(0, 1)
    graphs.extend([loop, parallel])
    for graph in graphs:
        full = tutte_polynomial(graph)
        for point in [(1, 1), (2, 0), (0, 2), (1, 2)]:
            assert sp.simplify(evaluate_at(graph, *point) - full.evaluate(*point)) == 0
    assert evaluate_at(nx.petersen_graph(), 1, 1) == 2000
    with pytest.raises(TypeError):
        evaluate_at(nx.DiGraph([(0, 1)]), 1, 1)


def test_cache_reuse_and_persistence(tmp_path: Path):
    cache = TutteCache()
    first = tutte_polynomial(nx.complete_graph(4), cache=cache)
    hits = cache.hits
    second = tutte_polynomial(nx.complete_graph(4), cache=cache)
    assert first == second
    assert cache.hits > hits

    path = tmp_path / "cache.json"
    tutte_polynomial(nx.petersen_graph(), cache=cache)
    cache.save(path)
    loaded = TutteCache.load(path)
    restored = tutte_polynomial(nx.petersen_graph(), cache=loaded)
    assert restored.evaluate(1, 1) == 2000

    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps({"version": 99, "entries": []}), encoding="utf-8")
    with pytest.raises(ValueError):
        TutteCache.load(bad)

    cache = TutteCache()
    for graph in nx.graph_atlas_g():
        if graph.order() == 0 or graph.size() > 8:
            continue
        assert tutte_polynomial(graph, cache=cache) == tutte_polynomial(graph)

    multi = nx.MultiGraph()
    multi.add_edge(0, 1)
    multi.add_edge(0, 1)
    assert tutte_polynomial(multi, cache=cache) == tutte_polynomial(multi)
    disconnected = nx.Graph()
    disconnected.add_edge(0, 1)
    disconnected.add_edge(2, 3)
    assert tutte_polynomial(disconnected, cache=cache) == tutte_polynomial(disconnected)


def test_serialization_round_trips():
    for graph in (nx.cycle_graph(5), nx.petersen_graph()):
        encoded = to_graph6(graph)
        assert tutte_polynomial(from_graph6(encoded)) == tutte_polynomial(graph)
        payload = graph_to_json(graph)
        assert tutte_polynomial(graph_from_json(payload)) == tutte_polynomial(graph)

    loop = nx.MultiGraph()
    loop.add_edge(0, 0)
    with pytest.raises(ValueError):
        to_graph6(loop)

    multi = nx.MultiGraph()
    multi.add_nodes_from([0, 1, 2])
    multi.add_edge(0, 1)
    multi.add_edge(0, 1)
    multi.add_edge(2, 2)
    restored = from_sparse6(to_sparse6(multi))
    assert tutte_polynomial(restored) == tutte_polynomial(multi)
    assert tutte_polynomial(graph_from_json(graph_to_json(multi))) == tutte_polynomial(multi)

    poly = tutte_polynomial(nx.complete_graph(4))
    assert polynomial_from_json(polynomial_to_json(poly)) == poly

    with pytest.raises(ValueError):
        graph_from_json({"vertices": [0]})
    with pytest.raises(ValueError):
        from_graph6("!!!")
    with pytest.raises(ValueError):
        from_sparse6("!!!")


def test_cli(tmp_path: Path, capsys):
    graph_path = tmp_path / "cycle.json"
    graph_path.write_text(json.dumps(graph_to_json(nx.cycle_graph(4))), encoding="utf-8")
    assert cli_main(["polynomial", str(graph_path)]) == 0
    printed = capsys.readouterr().out.replace(" ", "")
    assert "x**3+x**2+x+y" in printed

    petersen = tmp_path / "petersen.json"
    petersen.write_text(json.dumps(graph_to_json(nx.petersen_graph())), encoding="utf-8")
    assert cli_main(["evaluate", str(petersen), "--x", "1", "--y", "1"]) == 0
    assert capsys.readouterr().out.strip() == "2000"

    triangle = tmp_path / "k3.json"
    triangle.write_text(json.dumps(graph_to_json(nx.complete_graph(3))), encoding="utf-8")
    assert cli_main(["specialize", str(triangle), "--name", "chromatic"]) == 0
    printed = sp.expand(sp.sympify(capsys.readouterr().out.strip()))
    t = sp.symbols("t")
    assert sp.expand(printed - t * (t - 1) * (t - 2)) == 0

    assert cli_main(["inverse", "--poly", "x**3 + x**2 + x + y", "--max-vertices", "5", "--max-edges", "6"]) == 0
    output = capsys.readouterr().out
    assert "exhaustive" in output

    assert cli_main(["polynomial", str(tmp_path / "missing.json")]) != 0
    assert cli_main(["inverse", "--poly", "x**2 + 1"]) != 0
    assert cli_main(["not-a-command"]) != 0


def test_matroid_from_matrix():
    incidence = sp.Matrix(
        [
            [1, 0, -1],
            [-1, 1, 0],
            [0, -1, 1],
        ]
    )
    assert matroid_tutte_polynomial(incidence) == tutte_polynomial(nx.complete_graph(3))
    uniform = sp.Matrix([[1, 0, 1], [0, 1, 1]])
    assert str(matroid_tutte_polynomial(uniform).expression) == "x**2 + x + y"
    assert matroid_tutte_polynomial(uniform, field="GF(2)") == matroid_tutte_polynomial(uniform)
    assert matroid_tutte_polynomial([[0], [0]]).expression == sp.symbols("y") ** 2
    assert matroid_tutte_polynomial(sp.Matrix([[1, 0], [0, 0]])).expression == sp.symbols("x") * sp.symbols("y")

    diamond = nx.diamond_graph()
    columns = []
    nodes = list(diamond.nodes())
    for u, v in diamond.edges():
        column = [0] * len(nodes)
        column[nodes.index(u)] = 1
        column[nodes.index(v)] = -1
        columns.append(column)
    # columns are edge incidence vectors
    matrix = sp.Matrix(columns).T
    assert matroid_tutte_polynomial(matrix) == tutte_polynomial(diamond)
    with pytest.raises(ValueError):
        matroid_tutte_polynomial([["a", 1], [0, 1]])


def test_multivariate_tutte_matches_random_cluster():
    q, v = sp.symbols("q v")
    for graph in (nx.complete_graph(3), nx.cycle_graph(4)):
        left = multivariate_tutte(graph, q=q)
        right = random_cluster_partition(graph, q, v)
        assert sp.simplify(left - right) == 0
    loop = nx.MultiGraph()
    loop.add_node(0)
    loop.add_edge(0, 0)
    assert sp.simplify(multivariate_tutte(loop, q=q) - random_cluster_partition(loop, q, v)) == 0

    path = nx.path_graph(3)
    weighted = multivariate_tutte(path, weights=[sp.symbols("a"), sp.symbols("b")], q=q)
    a, b = sp.symbols("a b")
    expected = q**3 + (a + b) * q**2 + a * b * q
    assert sp.expand(weighted - expected) == 0

    with pytest.raises(ValueError):
        multivariate_tutte(path, weights={(0, 1): 1})

    parallel = nx.MultiGraph()
    parallel.add_edge(0, 1)
    parallel.add_edge(0, 1)
    value = multivariate_tutte(parallel, weights=[a, b], q=q)
    assert sp.degree(sp.Poly(sp.expand(value), a)) == 1
    assert sp.degree(sp.Poly(sp.expand(value), b)) == 1

    checked = 0
    for graph in nx.graph_atlas_g():
        if graph.order() == 0 or graph.size() > 8:
            continue
        assert sp.simplify(
            multivariate_tutte(graph, q=q) - random_cluster_partition(graph, q, v)
        ) == 0
        checked += 1
    assert checked > 50


def test_jones_polynomial_known_links():
    t = sp.symbols("t")
    assert jones_polynomial({"tait_graph": nx.Graph(), "writhe": 0}) == 1

    hopf = nx.MultiGraph()
    hopf.add_edge(0, 1)
    hopf.add_edge(0, 1)
    hopf_jones = sp.expand(jones_polynomial({"tait_graph": hopf, "writhe": 2}))
    assert sp.simplify(hopf_jones - (-(t ** sp.Rational(5, 2)) - t ** sp.Rational(1, 2))) == 0

    trefoil = jones_polynomial({"tait_graph": nx.cycle_graph(3), "writhe": 3})
    assert sp.expand(trefoil - (t + t**3 - t**4)) == 0

    mirrored = jones_polynomial(mirror_diagram({"tait_graph": nx.cycle_graph(3), "writhe": 3}))
    assert sp.simplify(mirrored - trefoil.subs({t: 1 / t})) == 0

    with pytest.raises(ValueError):
        jones_polynomial({"tait_graph": nx.cycle_graph(3), "writhe": 3, "alternating": False})

    tutte = tutte_polynomial(nx.cycle_graph(3))
    assert tutte.expression == sp.symbols("x") ** 2 + sp.symbols("x") + sp.symbols("y")


def test_equivalence_classes_and_uniqueness():
    classes = tutte_equivalence_classes(max_vertices=4, max_edges=5, multigraphs=True)
    pairs = tutte_equivalent_pairs(max_vertices=4, max_edges=5, multigraphs=True)
    assert pairs
    left, right = pairs[0]
    assert any(
        any(graphs_isomorphic(from_networkx(left), from_networkx(graph)) for graph in group)
        and any(graphs_isomorphic(from_networkx(right), from_networkx(graph)) for graph in group)
        for group in classes
    )
    for group in classes:
        polynomials = [tutte_polynomial(graph) for graph in group]
        assert all(poly == polynomials[0] for poly in polynomials)
        for i, graph in enumerate(group):
            for other in group[i + 1 :]:
                assert not graphs_isomorphic(from_networkx(graph), from_networkx(other))

    unique = is_tutte_unique(nx.cycle_graph(3), max_vertices=4, max_edges=4)
    assert unique.exhaustive
    assert unique.unique
    assert len(unique.matches) == 1

    not_unique = is_tutte_unique(left, max_vertices=4, max_edges=5)
    assert not_unique.exhaustive
    assert not not_unique.unique
    assert len(not_unique.matches) >= 2

    stopped = is_tutte_unique(nx.cycle_graph(3), max_vertices=4, max_edges=4, max_examined=1)
    assert not stopped.exhaustive
    assert not stopped.unique


def test_treewidth_agrees_with_deletion_and_rank():
    checked = 0
    for graph in nx.graph_atlas_g():
        if graph.order() == 0 or graph.size() > 8:
            continue
        tree = tutte_polynomial(graph, algorithm="treewidth")
        assert tree == tutte_polynomial(graph, algorithm="deletion")
        assert tree == tutte_polynomial(graph, algorithm="rank")
        checked += 1
    assert checked > 50
    for n in range(3, 13):
        assert tutte_polynomial(nx.cycle_graph(n), algorithm="treewidth") == tutte_polynomial(
            nx.cycle_graph(n)
        )
    assert tutte_polynomial(nx.path_graph(6), algorithm="treewidth") == tutte_polynomial(nx.path_graph(6))

    loop = nx.MultiGraph()
    loop.add_nodes_from([0, 1])
    loop.add_edge(0, 1)
    loop.add_edge(0, 0)
    assert tutte_polynomial(loop, algorithm="treewidth") == tutte_polynomial(loop)
    parallel = nx.MultiGraph()
    parallel.add_edge(0, 1)
    parallel.add_edge(0, 1)
    parallel.add_edge(1, 2)
    assert tutte_polynomial(parallel, algorithm="treewidth") == tutte_polynomial(parallel)

    with pytest.raises(ValueError):
        tutte_polynomial(nx.complete_graph(6), algorithm="treewidth", max_width=4)
