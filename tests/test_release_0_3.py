"""Tests for the 0.3.0 features."""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import networkx as nx
import pytest
import sympy as sp

from tuttepoly import (
    RibbonGraph,
    bollobas_riordan,
    check_tutte_inequalities,
    chromatic_polynomial,
    chromatic_roots,
    coefficient_sequence,
    flow_polynomial,
    flow_roots,
    grid_strip,
    is_self_dual,
    plane_ribbon_graph,
    plot_roots,
    potts_numeric,
    potts_partition,
    random_cluster_numeric,
    random_cluster_partition,
    signed_tutte_polynomial,
    strip_recurrence,
    strip_tutte_polynomial,
    tutte_polynomial,
)
from tuttepoly.duality import check_duality, planar_dual
from tuttepoly.numeric import NUMERIC_RELATIVE_TOLERANCE
from tuttepoly.ribbon import tutte_from_bollobas_riordan
from tuttepoly.roots import ROOT_IMAG_TOLERANCE
from tuttepoly.signed import tutte_from_positive_signed

ROOT = Path(__file__).resolve().parents[1]


def _diamond():
    return nx.diamond_graph()


def test_bollobas_riordan_plane_graphs_recover_tutte():
    for graph in (nx.cycle_graph(4), nx.complete_graph(4), _diamond()):
        ribbon = plane_ribbon_graph(graph)
        recovered = tutte_from_bollobas_riordan(bollobas_riordan(ribbon))
        expected = tutte_polynomial(graph).expression
        assert sp.expand(recovered - expected) == 0


def test_bollobas_riordan_two_loop_example():
    # Interlaced positive loops on one vertex: the published polynomial is
    # 1 + 2*y + y**2*z**2, and the full ribbon graph has one boundary component.
    ribbon = RibbonGraph([(0, 0), (0, 0)], {0: [0, 2, 1, 3]})
    x, y, z = sp.symbols("x y z")
    assert sp.expand(bollobas_riordan(ribbon) - (1 + 2 * y + y**2 * z**2)) == 0


def test_bollobas_riordan_reversed_rotation():
    ribbon = plane_ribbon_graph(nx.complete_graph(4))
    assert sp.expand(bollobas_riordan(ribbon) - bollobas_riordan(ribbon.reversed_rotation())) == 0


def test_bollobas_riordan_missing_dart_raises():
    with pytest.raises(ValueError, match="omits"):
        RibbonGraph([(0, 1)], {0: [0], 1: []})


def test_strip_polynomials_match_deletion():
    for length in range(1, 7):
        strip = strip_tutte_polynomial(2, length)
        direct = tutte_polynomial(grid_strip(2, length))
        assert strip == direct
    assert strip_tutte_polynomial(3, 3) == tutte_polynomial(grid_strip(3, 3))


def test_width_two_recurrence():
    x, y = sp.symbols("x y")
    polynomials = [strip_tutte_polynomial(2, length).expression for length in range(1, 7)]
    for length in range(4, 7):
        residual = (
            polynomials[length - 1]
            - (x**2 + x + 1 + y) * polynomials[length - 2]
            + x**2 * y * polynomials[length - 3]
        )
        assert sp.expand(residual) == 0
    recurrence = strip_recurrence(2)
    assert recurrence["order"] == 2
    assert sp.expand(recurrence["coefficients"][1] + (x**2 + x + 1 + y)) == 0
    assert sp.expand(recurrence["coefficients"][2] - x**2 * y) == 0


def test_width_one_paths():
    x = sp.symbols("x")
    for length in range(1, 9):
        polynomial = strip_tutte_polynomial(1, length)
        assert sp.expand(polynomial.expression - x ** (length - 1)) == 0


def test_unsupported_strip_width():
    with pytest.raises(ValueError, match="supported widths are 1, 2, 3"):
        strip_tutte_polynomial(4, 2)


def test_chromatic_and_flow_roots():
    roots = chromatic_roots(nx.complete_graph(3))
    assert len(roots) == 3
    for root, expected in zip(roots, (0, 1, 2)):
        assert abs(root - expected) <= ROOT_IMAG_TOLERANCE
    polynomial = chromatic_polynomial(nx.complete_graph(3))
    symbol = next(iter(polynomial.free_symbols))
    for root in roots:
        assert abs(complex(polynomial.subs(symbol, root))) <= 1e-6

    flow = flow_roots(nx.cycle_graph(4))
    assert any(abs(root - 1) <= ROOT_IMAG_TOLERANCE for root in flow)
    flow_poly = flow_polynomial(nx.cycle_graph(4))
    flow_symbol = next(iter(flow_poly.free_symbols))
    for root in flow:
        assert abs(complex(flow_poly.subs(flow_symbol, root))) <= 1e-6

    real_roots = chromatic_roots(nx.complete_graph(3), real_only=True)
    assert all(abs(root.imag) <= ROOT_IMAG_TOLERANCE for root in real_roots)


def test_chromatic_roots_reject_loop():
    graph = nx.MultiGraph()
    graph.add_edge(0, 0)
    with pytest.raises(ValueError, match="loop"):
        chromatic_roots(graph)


def test_plot_roots_optional(tmp_path):
    roots = chromatic_roots(nx.complete_graph(3))
    target = tmp_path / "roots.png"
    if importlib.util.find_spec("matplotlib") is None:
        with pytest.raises(ImportError, match="matplotlib"):
            plot_roots(roots, target)
    else:
        plot_roots(roots, target)
        assert target.is_file() and target.stat().st_size > 0


def test_numeric_random_cluster_and_potts():
    graphs = [nx.complete_graph(3), nx.cycle_graph(4), nx.path_graph(4)]
    loop = nx.MultiGraph()
    loop.add_edge(0, 0)
    parallel = nx.MultiGraph()
    parallel.add_edge(0, 1)
    parallel.add_edge(0, 1)
    graphs.extend([loop, parallel])
    for graph in graphs:
        for q in (2, 3, 10):
            for v in (0.5, -0.25):
                numeric = random_cluster_numeric(graph, q, v)
                exact = float(random_cluster_partition(graph, q, v))
                assert isinstance(numeric, float)
                assert abs(numeric - exact) <= NUMERIC_RELATIVE_TOLERANCE * max(1.0, abs(exact))
        numeric_potts = potts_numeric(graph, 4, 0.3)
        exact_potts = float(potts_partition(graph, 4, 0.3))
        assert abs(numeric_potts - exact_potts) <= NUMERIC_RELATIVE_TOLERANCE * max(1.0, abs(exact_potts))
    assert not isinstance(random_cluster_partition(nx.cycle_graph(3), 2, 1), float)


def test_numeric_rejects_non_numeric():
    q = sp.symbols("q")
    with pytest.raises(TypeError):
        random_cluster_numeric(nx.cycle_graph(3), q, 1)
    with pytest.raises(TypeError):
        potts_numeric(nx.cycle_graph(3), 2, q)


def test_signed_positive_specialization():
    loop = nx.MultiGraph()
    loop.add_edge(0, 0)
    cases = [
        (nx.complete_graph(3), 3, 1),
        (nx.cycle_graph(4), 4, 1),
        (loop, 1, 1),
    ]
    for graph, vertices, components in cases:
        edges = graph.number_of_edges()
        polynomial = signed_tutte_polynomial(graph, [1] * edges)
        recovered = tutte_from_positive_signed(polynomial, vertices, components)
        expected = tutte_polynomial(graph).expression
        assert sp.expand(sp.simplify(recovered - expected)) == 0


def test_signed_bridge_base_values():
    bridge = nx.Graph()
    bridge.add_edge(0, 1)
    A, B, d = sp.symbols("A B d")
    positive = signed_tutte_polynomial(bridge, [1])
    negative = signed_tutte_polynomial(bridge, [-1])
    assert sp.expand(positive - (A + B * d)) == 0
    assert sp.expand(negative - (A * d + B)) == 0


def test_signed_cycle_changes_with_sign():
    graph = nx.cycle_graph(3)
    positive = signed_tutte_polynomial(graph, [1, 1, 1])
    mixed = signed_tutte_polynomial(graph, [1, 1, -1])
    assert sp.expand(positive - mixed) != 0


def test_signed_missing_or_invalid_sign():
    graph = nx.cycle_graph(3)
    with pytest.raises(ValueError):
        signed_tutte_polynomial(graph, [1, 1])
    with pytest.raises(ValueError):
        signed_tutte_polynomial(graph, [1, 1, 0])


def test_signed_diamond_recurrence():
    graph = _diamond()
    edges = list(graph.edges())
    # Pick an ordinary edge: the diamond has ordinary edges.
    signs = [1] * len(edges)
    ordinary_index = None
    for index, (u, v) in enumerate(edges):
        reduced = graph.copy()
        reduced.remove_edge(u, v)
        if nx.is_connected(reduced):
            ordinary_index = index
            break
    assert ordinary_index is not None
    A, B, _d = sp.symbols("A B d")

    def value(current, current_signs):
        return signed_tutte_polynomial(current, current_signs)

    deleted = graph.copy()
    u, v = edges[ordinary_index]
    deleted.remove_edge(u, v)
    deleted_signs = signs[:ordinary_index] + signs[ordinary_index + 1 :]
    positive = value(graph, signs)
    contracted, contracted_signs = _contract_signed(graph, signs, ordinary_index)
    right = sp.expand(
        B * value(deleted, deleted_signs) + A * signed_tutte_polynomial(contracted, contracted_signs)
    )
    assert sp.expand(positive - right) == 0

    negative_signs = list(signs)
    negative_signs[ordinary_index] = -1
    negative = value(graph, negative_signs)
    deleted_negative = negative_signs[:ordinary_index] + negative_signs[ordinary_index + 1 :]
    contracted_negative_graph, contracted_negative = _contract_signed(
        graph, negative_signs, ordinary_index
    )
    right_negative = sp.expand(
        A * value(deleted, deleted_negative)
        + B * signed_tutte_polynomial(contracted_negative_graph, contracted_negative)
    )
    assert sp.expand(negative - right_negative) == 0


def _contract_signed(graph, signs, index):
    from tuttepoly.graph import Multigraph

    edges = list(graph.edges())
    u, v = edges[index]
    contracted = Multigraph(vertex for vertex in graph.nodes() if vertex != v)
    contracted_signs = []
    for position, ((a, b), sign) in enumerate(zip(edges, signs)):
        if position == index:
            continue
        aa = u if a == v else a
        bb = u if b == v else b
        contracted.add_edge(aa, bb)
        contracted_signs.append(sign)
    return contracted, contracted_signs


def test_merino_welsh_checks():
    for graph in (nx.complete_graph(4), nx.cycle_graph(5), _diamond()):
        result = check_tutte_inequalities(graph)
        tutte = tutte_polynomial(graph)
        assert result.spanning_trees == int(tutte.evaluate(1, 1))
        assert result.acyclic_orientations == int(tutte.evaluate(2, 0))
        assert result.totally_cyclic_orientations == int(tutte.evaluate(0, 2))
        assert result.hypotheses_hold
        assert result.original_holds is True
        assert "not a proof" in result.message

    tree = check_tutte_inequalities(nx.path_graph(4))
    assert tree.hypotheses_hold is False
    assert tree.original_holds is not True
    assert tree.additive_holds is not True
    assert tree.multiplicative_holds is not True
    assert "bridge" in tree.message

    loop = nx.MultiGraph()
    loop.add_nodes_from([0, 1, 2])
    loop.add_edge(0, 1)
    loop.add_edge(1, 2)
    loop.add_edge(2, 0)
    loop.add_edge(0, 0)
    looped = check_tutte_inequalities(loop)
    assert looped.hypotheses_hold is False
    assert looped.original_holds is not True
    assert "loop" in looped.message

    petersen = check_tutte_inequalities(nx.petersen_graph())
    assert petersen.coefficients_nonnegative is True


def test_coefficient_sequence_cycle():
    tutte = tutte_polynomial(nx.cycle_graph(4))
    sequence = coefficient_sequence(tutte, axis="x")
    x, y = sp.symbols("x y")
    univariate = sp.Poly(sp.expand(tutte.expression.subs({y: 1})), x)
    expected = [int(univariate.coeff_monomial(x**power)) for power in range(univariate.degree() + 1)]
    assert sequence == expected


def test_parallel_workers_match_serial():
    graphs = [nx.petersen_graph()]
    disjoint = nx.disjoint_union(nx.complete_graph(3), nx.complete_graph(3))
    graphs.append(disjoint)
    loop = nx.MultiGraph()
    loop.add_edge(0, 1)
    loop.add_edge(1, 1)
    graphs.append(loop)
    for graph in graphs:
        assert tutte_polynomial(graph, workers=2) == tutte_polynomial(graph, workers=1)
    first = tutte_polynomial(nx.petersen_graph(), workers=2)
    second = tutte_polynomial(nx.petersen_graph(), workers=2)
    assert first == second


def test_parallel_four_components():
    graph = nx.complete_graph(3)
    for _ in range(3):
        graph = nx.disjoint_union(graph, nx.complete_graph(3))
    parallel = tutte_polynomial(graph, workers=2)
    component = tutte_polynomial(nx.complete_graph(3))
    product = component.expression ** 4
    assert sp.expand(parallel.expression - product) == 0


def test_invalid_worker_count():
    with pytest.raises(ValueError):
        tutte_polynomial(nx.cycle_graph(3), workers=0)
    with pytest.raises(ValueError):
        tutte_polynomial(nx.cycle_graph(3), workers=-2)


def test_sparse_coefficients_and_integer_evaluation():
    for graph in (nx.complete_graph(4), nx.petersen_graph()):
        tutte = tutte_polynomial(graph)
        triples = tutte.nonzero_coefficients()
        table = tutte.table()
        assert triples == sorted((i, j, coeff) for (i, j), coeff in table.items() if coeff)
        assert all(isinstance(coeff, int) for _i, _j, coeff in triples)
    petersen = tutte_polynomial(nx.petersen_graph())
    value = petersen.evaluate_integer(1, 1)
    assert value == 2000
    assert isinstance(value, int)
    with pytest.raises(ValueError):
        petersen.evaluate_integer(1.5, 1)

    sparse = tutte_polynomial(nx.path_graph(3))
    # Path polynomial is x**2, so the matrix has a zero column and no invented entries.
    assert sparse.nonzero_coefficients() == [(2, 0, 1)]

    for graph in (nx.cycle_graph(5), _diamond()):
        tutte = tutte_polynomial(graph)
        for point in ((1, 1), (2, 0), (0, 2), (2, 1)):
            assert tutte.evaluate_integer(*point) == int(tutte.evaluate(*point))


def test_self_dual_plane_graphs():
    assert is_self_dual(nx.complete_graph(4)) is True
    assert is_self_dual(nx.cycle_graph(4)) is False
    dual = planar_dual(nx.cycle_graph(4))
    assert dual.number_of_nodes() == 2
    assert dual.number_of_edges() == 4

    planar, embedding = nx.check_planarity(nx.complete_graph(4), counterexample=False)
    assert planar
    rotation = {vertex: list(embedding.neighbors_cw_order(vertex)) for vertex in nx.complete_graph(4)}
    supplied_dual = planar_dual(nx.complete_graph(4), embedding=rotation)
    assert is_self_dual(nx.complete_graph(4), embedding=rotation) is True
    assert check_duality(nx.complete_graph(4), embedding=rotation) is True
    assert tutte_polynomial(supplied_dual) == tutte_polynomial(nx.complete_graph(4)).swap_variables()

    with pytest.raises(ValueError, match="rotation system"):
        planar_dual(nx.complete_graph(4), embedding={0: [1, 2, 3]})


def test_benchmark_smoke(tmp_path):
    script = ROOT / "benchmarks" / "run_benchmarks.py"
    output = tmp_path / "bench.json"
    completed = subprocess.run(
        [sys.executable, str(script), "--graphs", "K_4", "--json", str(output)],
        check=True,
        capture_output=True,
        text=True,
    )
    assert "K_4" in completed.stdout
    payload = json.loads(output.read_text(encoding="utf-8"))
    assert "python_version" in payload
    names = {row["graph"] for row in payload["rows"]}
    algorithms = {row["algorithm"] for row in payload["rows"]}
    assert "K_4" in names
    assert "deletion" in algorithms
    assert "evaluate_at" in algorithms
    timed = [row for row in payload["rows"] if row["graph"] == "K_4" and row["algorithm"] in {"deletion", "evaluate_at"}]
    assert timed and all(row["seconds"] > 0 for row in timed)
