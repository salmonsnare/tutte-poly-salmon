"""Specializations of the Tutte polynomial."""

import networkx as nx
import sympy as sp

from tuttepoly import (
    acyclic_orientation_count,
    check_duality,
    chromatic_polynomial,
    connected_spanning_subgraph_count,
    evaluate,
    flow_polynomial,
    reliability_polynomial,
    spanning_forest_count,
    spanning_tree_count,
    tutte_polynomial,
)


def main() -> None:
    graph = nx.complete_graph(4)
    tutte = tutte_polynomial(graph)
    print("T(K4) =", tutte.expression)
    print("chromatic", chromatic_polynomial(graph))
    print("flow", flow_polynomial(graph))
    print("spanning trees", spanning_tree_count(graph))
    print("spanning forests", spanning_forest_count(graph))
    print("connected spanning subgraphs", connected_spanning_subgraph_count(graph))
    print("acyclic orientations", acyclic_orientation_count(graph))
    print("T(1, 1) =", evaluate(graph, 1, 1))
    p = sp.symbols("p")
    print("reliability", reliability_polynomial(graph, p))
    print("planar duality holds", check_duality(graph))


if __name__ == "__main__":
    main()
