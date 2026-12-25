"""Edge selectors, point evaluation, serialization, and related 0.2.0 features."""

import networkx as nx
import sympy as sp

from tuttepoly import (
    TutteCache,
    evaluate_at,
    from_sparse6,
    jones_polynomial,
    matroid_tutte_polynomial,
    multivariate_tutte,
    to_sparse6,
    tutte_equivalence_classes,
    tutte_polynomial,
)


def main() -> None:
    graph = nx.petersen_graph()
    cache = TutteCache()
    first = tutte_polynomial(graph, edge_selector="minsdeg", cache=cache)
    second = tutte_polynomial(graph, edge_selector="vorder", cache=cache)
    assert first == second
    assert evaluate_at(graph, 1, 1) == 2000
    assert tutte_polynomial(nx.cycle_graph(8), algorithm="treewidth") == tutte_polynomial(
        nx.cycle_graph(8)
    )

    multi = nx.MultiGraph()
    multi.add_edge(0, 1)
    multi.add_edge(0, 1)
    multi.add_edge(1, 1)
    assert tutte_polynomial(from_sparse6(to_sparse6(multi))) == tutte_polynomial(multi)

    uniform = sp.Matrix([[1, 0, 1], [0, 1, 1]])
    print("U(2,3)", matroid_tutte_polynomial(uniform).expression)
    q, v = sp.symbols("q v")
    print("random cluster", multivariate_tutte(nx.cycle_graph(3), q=q))
    print("trefoil", jones_polynomial({"tait_graph": nx.cycle_graph(3), "writhe": 3}))
    classes = tutte_equivalence_classes(max_vertices=4, max_edges=4, multigraphs=False)
    print("classes", len(classes))


if __name__ == "__main__":
    main()
