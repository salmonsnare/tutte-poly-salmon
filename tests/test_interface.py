"""NetworkX conversion and result shapes."""

import networkx as nx
import numpy as np

from tuttepoly import from_networkx, to_networkx, tutte_polynomial


def test_conversion_round_trip_preserves_loops_and_parallel_edges():
    graph = nx.MultiGraph()
    graph.add_nodes_from([0, 1, 2])
    graph.add_edge(0, 1)
    graph.add_edge(0, 1)
    graph.add_edge(1, 1)
    internal = from_networkx(graph)
    back = to_networkx(internal)
    assert back.number_of_edges() == 3
    assert tutte_polynomial(graph) == tutte_polynomial(back)


def test_coefficient_matrix_matches_expression():
    result = tutte_polynomial(nx.complete_graph(3))
    matrix = result.coefficients
    assert isinstance(matrix, np.ndarray)
    assert int(matrix[2, 0]) == 1
    assert int(matrix[0, 1]) == 1
    assert result.polynomial.as_expr() == result.expression
