"""Planar duality and inverse search."""

import networkx as nx
import pytest
import sympy as sp

from tuttepoly import (
    InvalidTuttePolynomial,
    check_duality,
    graphs_from_tutte,
    read_invariants,
    tutte_equivalent_pairs,
    tutte_polynomial,
)
from tuttepoly.graph import graphs_isomorphic, from_networkx


def test_duality_on_planar_examples():
    for graph in (
        nx.cycle_graph(3),
        nx.cycle_graph(5),
        nx.complete_graph(4),
        nx.diamond_graph(),
        nx.path_graph(4),
        nx.wheel_graph(5),
    ):
        assert check_duality(graph)


def test_invalid_polynomial_raises():
    x, y = sp.symbols("x y")
    with pytest.raises(InvalidTuttePolynomial):
        read_invariants(x**2 + 1)
    with pytest.raises(InvalidTuttePolynomial):
        graphs_from_tutte(x - y)


def test_inverse_round_trip_small_graphs():
    samples = [
        nx.cycle_graph(3),
        nx.cycle_graph(4),
        nx.complete_graph(4),
        nx.path_graph(3),
        nx.diamond_graph(),
    ]
    for graph in samples:
        result = graphs_from_tutte(
            tutte_polynomial(graph).expression,
            max_vertices=5,
            max_edges=8,
        )
        assert result.graphs
        assert any(
            graphs_isomorphic(from_networkx(found), from_networkx(graph))
            or tutte_polynomial(found) == tutte_polynomial(graph)
            for found in result.graphs
        )
        assert all(tutte_polynomial(found) == tutte_polynomial(graph) for found in result.graphs)
        # The original isomorphism class is present when it fits the connected search.
        assert any(
            graphs_isomorphic(from_networkx(found), from_networkx(graph))
            for found in result.graphs
        )


def test_inverse_reports_limits_and_coefficient_matrix():
    matrix = tutte_polynomial(nx.cycle_graph(3)).coefficients
    result = graphs_from_tutte(matrix, max_vertices=4, max_edges=6)
    assert result.exhaustive
    assert not result.stopped_early
    assert "exhaustive" in result.message


def test_tutte_equivalent_pairs_are_nonisomorphic():
    pairs = tutte_equivalent_pairs(max_vertices=4, max_edges=5, multigraphs=True)
    assert pairs
    left, right = pairs[0]
    assert tutte_polynomial(left) == tutte_polynomial(right)
    assert not graphs_isomorphic(from_networkx(left), from_networkx(right))
