"""Recover example graphs from a Tutte polynomial."""

import networkx as nx
import sympy as sp

from tuttepoly import InvalidTuttePolynomial, graphs_from_tutte, tutte_polynomial


def main() -> None:
    target = tutte_polynomial(nx.cycle_graph(4)).expression
    result = graphs_from_tutte(target, max_vertices=5, max_edges=6)
    print(result.message)
    print("families", result.families)
    for graph in result.graphs:
        print(graph.number_of_nodes(), sorted(graph.edges()))
        assert tutte_polynomial(graph) == tutte_polynomial(nx.cycle_graph(4))

    x, y = sp.symbols("x y")
    try:
        graphs_from_tutte(x**2 + 1)
    except InvalidTuttePolynomial as exc:
        print("rejected invalid input:", exc)


if __name__ == "__main__":
    main()
