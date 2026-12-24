"""Known Tutte polynomials and classical evaluations."""

import networkx as nx
import sympy as sp

from tuttepoly import (
    acyclic_orientation_count,
    chromatic_polynomial,
    connected_spanning_subgraph_count,
    flow_polynomial,
    spanning_forest_count,
    spanning_tree_count,
    tutte_polynomial,
)
from tuttepoly.graph import Multigraph


x, y = sp.symbols("x y")


def test_k3():
    result = tutte_polynomial(nx.complete_graph(3))
    assert sp.expand(result.expression - (x**2 + x + y)) == 0
    assert result.coefficient(2, 0) == 1
    assert result.coefficient(0, 1) == 1


def test_k4():
    result = tutte_polynomial(nx.complete_graph(4))
    expected = x**3 + 3 * x**2 + 4 * x * y + 2 * x + y**3 + 3 * y**2 + 2 * y
    assert sp.expand(result.expression - expected) == 0
    assert spanning_tree_count(nx.complete_graph(4)) == 16


def test_cycles():
    for n in range(3, 8):
        result = tutte_polynomial(nx.cycle_graph(n))
        expected = y + sum(x**i for i in range(1, n))
        assert sp.expand(result.expression - expected) == 0


def test_trees():
    for n in range(1, 8):
        result = tutte_polynomial(nx.path_graph(n))
        assert sp.expand(result.expression - x ** (n - 1)) == 0


def test_theta_and_multiedges_and_loops():
    theta = Multigraph([0, 1, 2, 3], [(0, 2), (2, 1), (0, 3), (3, 1), (0, 1)])
    result = tutte_polynomial(theta)
    rank = tutte_polynomial(theta, algorithm="rank")
    assert result == rank

    parallel = nx.MultiGraph()
    parallel.add_edge(0, 1)
    parallel.add_edge(0, 1)
    assert sp.expand(tutte_polynomial(parallel).expression - (x + y)) == 0

    loop = nx.MultiGraph()
    loop.add_node(0)
    loop.add_edge(0, 0)
    assert tutte_polynomial(loop).expression == y


def test_petersen_spanning_trees():
    graph = nx.petersen_graph()
    result = tutte_polynomial(graph)
    assert result.evaluate(1, 1) == 2000
    assert spanning_tree_count(graph) == 2000


def test_specializations_on_cycle():
    cycle = nx.cycle_graph(4)
    t = sp.symbols("t")
    assert sp.expand(chromatic_polynomial(cycle) - t * (t - 1) * (t**2 - 3 * t + 3)) == 0
    assert sp.expand(flow_polynomial(cycle) - (t - 1)) == 0
    assert spanning_forest_count(cycle) == 15
    assert connected_spanning_subgraph_count(cycle) == 5
    assert acyclic_orientation_count(cycle) == 14
