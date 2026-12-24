"""Find Tutte-equivalent non-isomorphic pairs among small graphs."""

from tuttepoly import tutte_equivalent_pairs, tutte_polynomial
from tuttepoly.graph import from_networkx, graphs_isomorphic


def main() -> None:
    pairs = tutte_equivalent_pairs(max_vertices=4, max_edges=5, multigraphs=True)
    print("pairs found", len(pairs))
    left, right = pairs[0]
    print("left ", sorted(left.edges()))
    print("right", sorted(right.edges()))
    print("Tutte", tutte_polynomial(left).expression)
    assert tutte_polynomial(left) == tutte_polynomial(right)
    assert not graphs_isomorphic(from_networkx(left), from_networkx(right))


if __name__ == "__main__":
    main()
