"""Compute Tutte polynomials from NetworkX graphs."""

import networkx as nx

from tuttepoly import from_networkx, to_networkx, tutte_polynomial


def main() -> None:
    cycle = nx.cycle_graph(5)
    result = tutte_polynomial(cycle)
    print("C5", result.expression)
    print("coefficients")
    print(result.coefficients)

    multi = nx.MultiGraph()
    multi.add_edge("a", "b")
    multi.add_edge("a", "b")
    multi.add_edge("b", "b")
    print("parallel edges and a loop", tutte_polynomial(multi).expression)

    internal = from_networkx(multi)
    restored = to_networkx(internal)
    assert tutte_polynomial(restored) == tutte_polynomial(multi)

    rank = tutte_polynomial(cycle, algorithm="rank")
    activity = tutte_polynomial(cycle, algorithm="activity")
    assert result == rank == activity
    print("algorithms agree on C5")


if __name__ == "__main__":
    main()
