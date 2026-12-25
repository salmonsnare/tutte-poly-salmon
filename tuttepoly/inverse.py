"""Inverse search: example graphs with a prescribed Tutte polynomial."""

from __future__ import annotations
from typing import Any

from dataclasses import dataclass, field
from itertools import combinations_with_replacement

import networkx as nx
import sympy as sp

from tuttepoly.compute import tutte_polynomial
from tuttepoly.graph import Multigraph, canonical_key, from_networkx, graphs_isomorphic, to_networkx
from tuttepoly.poly import TuttePolynomial, parse_polynomial


class InvalidTuttePolynomial(ValueError):
    """Raised when an input fails necessary conditions for a Tutte polynomial."""


@dataclass
class TutteInvariants:
    """Invariants read from a candidate Tutte polynomial."""

    edges: int
    rank: int
    nullity: int
    spanning_forests_bases: int
    connected_vertices: int
    divisible_by_x: bool
    divisible_by_y: bool
    beta_equal: bool


@dataclass
class InverseSearchResult:
    """Result of an inverse Tutte search.

    Attributes
    ----------
    graphs : list of networkx.MultiGraph
        Non-isomorphic matches found within the limits.
    exhaustive : bool
        True if every connected multigraph within the limits was examined.
    stopped_early : bool
        True if the search hit ``max_examined`` before finishing.
    max_vertices, max_edges : int
        Search limits.
    examined : int
        Number of candidate graphs whose Tutte polynomial was computed.
    invariants : TutteInvariants
        Necessary invariants read from the input.
    message : str
        Human-readable summary of exhaustiveness and limits.
    """

    graphs: list[Any]
    exhaustive: bool
    stopped_early: bool
    max_vertices: int
    max_edges: int
    examined: int
    invariants: TutteInvariants
    message: str
    families: list[str] = field(default_factory=list)


def read_invariants(polynomial: Any) -> TutteInvariants:
    """Read necessary Tutte invariants and reject inputs that fail them.

    The checks are:

    * every coefficient is a nonnegative integer;
    * ``T(2, 2) = 2^m`` for an integer ``m``, the number of edges;
    * the degree in ``x`` is the rank ``r`` and the degree in ``y`` is the
      nullity ``m - r``;
    * the constant term is 1 if ``m = 0`` and 0 otherwise;
    * ``T(1, 1)`` is a positive integer.

    Raises
    ------
    InvalidTuttePolynomial
        If any checked condition fails.
    """
    tutte = parse_polynomial(polynomial)
    table = tutte.table()
    if not table:
        raise InvalidTuttePolynomial("the zero polynomial is not a Tutte polynomial")
    for coeff in table.values():
        if coeff < 0:
            raise InvalidTuttePolynomial("Tutte coefficients must be nonnegative")
    value_22 = tutte.evaluate(2, 2)
    if not value_22.is_integer or value_22 <= 0:
        raise InvalidTuttePolynomial("T(2, 2) must be a positive integer power of 2")
    edges = int(value_22).bit_length() - 1
    if int(value_22) != 1 << edges:
        raise InvalidTuttePolynomial(
            f"T(2, 2) = {int(value_22)} is not a power of 2, so it is not 2^m"
        )
    rank = tutte.degree_x()
    nullity = tutte.degree_y()
    if rank < 0 or nullity < 0:
        raise InvalidTuttePolynomial("could not read the rank and nullity")
    if rank + nullity != edges:
        raise InvalidTuttePolynomial(
            f"degree in x plus degree in y is {rank + nullity}, but T(2, 2) gives m = {edges}"
        )
    constant = tutte.coefficient(0, 0)
    if edges == 0:
        if table != {(0, 0): 1}:
            raise InvalidTuttePolynomial("the only Tutte polynomial with no edges is 1")
    elif constant != 0:
        raise InvalidTuttePolynomial("a Tutte polynomial of a graph with an edge has zero constant term")
    bases = tutte.evaluate(1, 1)
    if not bases.is_integer or bases < 1:
        raise InvalidTuttePolynomial("T(1, 1) must be a positive integer")
    expression = tutte.expression
    x, y = sp.symbols("x y")
    return TutteInvariants(
        edges=edges,
        rank=rank,
        nullity=nullity,
        spanning_forests_bases=int(bases),
        connected_vertices=rank + 1,
        divisible_by_x=sp.div(expression, x)[1] == 0,
        divisible_by_y=sp.div(expression, y)[1] == 0,
        beta_equal=tutte.coefficient(1, 0) == tutte.coefficient(0, 1),
    )


def graphs_from_tutte(
    polynomial: Any,
    max_vertices: int = 6,
    max_edges: int = 12,
    max_examined: int = 20000,
    connected_only: bool = True,
) -> InverseSearchResult:
    """Return example graphs whose Tutte polynomial equals ``polynomial``.

    The search first rejects inputs that fail the necessary conditions in
    :func:`read_invariants`. It then recognises forests, cycles, complete
    graphs, bundles of parallel edges, theta graphs, and wheels when those
    families fit the limits. Remaining connected multigraphs with the rank and
    edge count forced by the polynomial are enumerated up to ``max_vertices``
    and ``max_edges``.

    Isolated vertices do not change the Tutte polynomial. Returned graphs have
    no isolated vertices. A connected match on rank ``r`` therefore has
    ``r + 1`` vertices.

    Parameters
    ----------
    polynomial :
        SymPy expression, coefficient matrix, or :class:`~tuttepoly.poly.TuttePolynomial`.
    max_vertices, max_edges : int
        Inclusive limits for generated graphs.
    max_examined : int
        Stop after this many Tutte evaluations and mark the search incomplete.
    connected_only : bool, default True
        If True, search connected graphs. Pure powers of ``x`` also return
        forests from the family recogniser.

    Returns
    -------
    InverseSearchResult
    """
    invariants = read_invariants(polynomial)
    target = parse_polynomial(polynomial)
    matches: list[Multigraph] = []
    families: list[str] = []
    examined = 0

    def consider(graph: Multigraph, family: str | None = None) -> None:
        nonlocal examined
        graph = graph.without_isolates()
        if graph.order() > max_vertices or graph.size() > max_edges:
            return
        if connected_only and graph.order() and graph.component_count() != 1 and family != "forest":
            return
        examined += 1
        if tutte_polynomial(graph) == target and not _seen(matches, graph):
            matches.append(graph)
            if family and family not in families:
                families.append(family)

    for graph, family in _family_candidates(invariants, max_vertices, max_edges):
        consider(graph, family)

    exhaustive = True
    stopped_early = False
    n = invariants.connected_vertices
    m = invariants.edges
    if n <= max_vertices and m <= max_edges:
        for graph in _connected_multigraphs(n, m):
            if examined >= max_examined:
                exhaustive = False
                stopped_early = True
                break
            consider(graph)
    else:
        exhaustive = False

    if invariants.edges == 0:
        consider(Multigraph([0]), "edgeless")

    nx_graphs = [to_networkx(graph, multigraph=True) for graph in matches]
    if stopped_early:
        message = (
            f"Search stopped after examining {examined} graphs; "
            f"the list is not exhaustive within n <= {max_vertices}, m <= {max_edges}."
        )
    elif exhaustive:
        message = (
            f"Search was exhaustive for connected multigraphs with "
            f"n <= {max_vertices} and m <= {max_edges}."
        )
    else:
        message = (
            f"The polynomial forces rank {invariants.rank} and {invariants.edges} edges, "
            f"which lies outside n <= {max_vertices}, m <= {max_edges}. "
            "Only family candidates inside the limits were checked."
        )
    return InverseSearchResult(
        graphs=nx_graphs,
        exhaustive=exhaustive and not stopped_early,
        stopped_early=stopped_early,
        max_vertices=max_vertices,
        max_edges=max_edges,
        examined=examined,
        invariants=invariants,
        message=message,
        families=families,
    )


def tutte_equivalence_classes(
    max_vertices: int = 5,
    max_edges: int = 8,
    multigraphs: bool = True,
    max_examined: int | None = None,
) -> list[list[nx.MultiGraph]]:
    """Return Tutte-equivalence classes of small connected graphs.

    Each class contains one graph for each non-isomorphic graph found with the
    same Tutte polynomial. Classes are ordered by the coefficient table of
    that polynomial.
    """
    buckets: dict[tuple[Any, ...], list[Multigraph]] = {}
    examined = 0
    for n in range(1, max_vertices + 1):
        max_m = max_edges if multigraphs else min(max_edges, n * (n - 1) // 2)
        for m in range(0, max_m + 1):
            generator = (
                _connected_multigraphs(n, m) if multigraphs else _connected_simple_graphs(n, m)
            )
            for graph in generator:
                if max_examined is not None and examined >= max_examined:
                    break
                examined += 1
                key = tuple(sorted(tutte_polynomial(graph).table().items()))
                buckets.setdefault(key, []).append(graph)
    classes = []
    for key in sorted(buckets):
        unique: list[Multigraph] = []
        for graph in buckets[key]:
            if not _seen(unique, graph):
                unique.append(graph)
        classes.append([to_networkx(graph, multigraph=True) for graph in unique])
    return classes


@dataclass
class TutteUniquenessResult:
    """Result of a bounded Tutte-uniqueness check."""

    unique: bool
    exhaustive: bool
    matches: list[Any]
    message: str


def is_tutte_unique(
    graph: Any,
    max_vertices: int = 5,
    max_edges: int = 8,
    multigraphs: bool = True,
    max_examined: int | None = None,
) -> TutteUniquenessResult:
    """Check whether ``graph`` is Tutte-unique within the search limits.

    Uniqueness is reported as true only when the search is exhaustive and
    every match is isomorphic to ``graph``.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    target = tutte_polynomial(internal)
    matches: list[Multigraph] = []
    examined = 0
    exhaustive = True
    for n in range(1, max_vertices + 1):
        max_m = max_edges if multigraphs else min(max_edges, n * (n - 1) // 2)
        for m in range(0, max_m + 1):
            generator = (
                _connected_multigraphs(n, m) if multigraphs else _connected_simple_graphs(n, m)
            )
            for candidate in generator:
                if max_examined is not None and examined >= max_examined:
                    exhaustive = False
                    break
                examined += 1
                if tutte_polynomial(candidate) == target and not _seen(matches, candidate):
                    matches.append(candidate)
            if not exhaustive:
                break
        if not exhaustive:
            break
    unique = exhaustive and len(matches) == 1 and graphs_isomorphic(matches[0], internal)
    if not exhaustive:
        message = (
            f"Search stopped after examining {examined} graphs; "
            "uniqueness is not decided within the limits."
        )
    elif unique:
        message = "The graph is Tutte-unique within the exhaustive search limits."
    else:
        message = "The graph is not Tutte-unique within the exhaustive search limits."
    return TutteUniquenessResult(
        unique=unique,
        exhaustive=exhaustive,
        matches=[to_networkx(match, multigraph=True) for match in matches],
        message=message,
    )


def tutte_equivalent_pairs(
    max_vertices: int = 5,
    max_edges: int = 8,
    multigraphs: bool = True,
) -> list[tuple[nx.MultiGraph, nx.MultiGraph]]:
    """Find Tutte-equivalent non-isomorphic pairs among small graphs.

    The search enumerates connected graphs within the limits, groups them by
    Tutte polynomial, and returns one representative pair from each class that
    contains at least two non-isomorphic graphs.

    Returns
    -------
    list of pairs of networkx.MultiGraph
    """
    buckets: dict[tuple[Any, ...], list[Multigraph]] = {}
    for n in range(1, max_vertices + 1):
        max_m = max_edges if multigraphs else min(max_edges, n * (n - 1) // 2)
        for m in range(0, max_m + 1):
            generator = _connected_multigraphs(n, m) if multigraphs else _connected_simple_graphs(n, m)
            for graph in generator:
                key = tuple(sorted(tutte_polynomial(graph).table().items()))
                buckets.setdefault(key, []).append(graph)
    pairs = []
    for graphs in buckets.values():
        unique: list[Multigraph] = []
        for graph in graphs:
            if not _seen(unique, graph):
                unique.append(graph)
        if len(unique) >= 2:
            pairs.append(
                (
                    to_networkx(unique[0], multigraph=True),
                    to_networkx(unique[1], multigraph=True),
                )
            )
    return pairs


def _seen(graphs: list[Multigraph], candidate: Multigraph) -> bool:
    return any(graphs_isomorphic(graph, candidate) for graph in graphs)


def _family_candidates(invariants: TutteInvariants, max_vertices: int, max_edges: int) -> Any:
    r = invariants.rank
    m = invariants.edges
    n = invariants.connected_vertices
    if m == 0:
        yield Multigraph([0]), "edgeless"
        return
    if r == m:
        # Forest of rank r. Connected trees on r+1 vertices.
        if n <= max_vertices and m <= max_edges:
            for tree in nx.nonisomorphic_trees(n):
                yield from_networkx(tree), "tree"
        # Disconnected forests without isolates: components are trees.
        if m <= max_edges:
            for forest in _forests(m, max_vertices):
                yield forest, "forest"
    if n <= max_vertices and m == n and n >= 2:
        yield from_networkx(nx.cycle_graph(n)), "cycle"
    if n <= max_vertices and m == n * (n - 1) // 2:
        yield from_networkx(nx.complete_graph(n)), "complete"
    if n == 2 and m <= max_edges:
        yield Multigraph([0, 1], [(0, 1)] * m), "bundle"
    if n <= max_vertices and m <= max_edges:
        for theta in _theta_graphs(n, m):
            yield theta, "theta"
        if n >= 4 and m == 2 * (n - 1):
            yield from_networkx(nx.wheel_graph(n)), "wheel"


def _forests(edges: int, max_vertices: int) -> Any:
    """Yield forests with exactly ``edges`` edges and no isolated vertices."""
    # A forest with e edges and no isolates has between e+1 and 2e vertices
    # if every component is a single edge, or e+1 if it is a tree.
    for n in range(edges + 1, min(max_vertices, 2 * edges) + 1):
        # Generate forests as disjoint unions of trees by partitions of edges.
        for partition in _partitions(edges):
            if sum(part + 1 for part in partition) != n:
                continue
            yield from _forest_from_partition(partition)


def _forest_from_partition(partition: tuple[int, ...]) -> Any:
    graphs = []
    for size in partition:
        trees = list(nx.nonisomorphic_trees(size + 1))
        graphs.append(trees)
    # Cartesian product of tree choices, then disjoint union. Keep it small.
    def rec(index: Any, current_edges: Any, offset: Any) -> Any:
        if index == len(graphs):
            yield Multigraph(range(offset), current_edges)
            return
        for tree in graphs[index]:
            mapping = {node: node + offset for node in tree.nodes()}
            edges = current_edges + [(mapping[u], mapping[v]) for u, v in tree.edges()]
            yield from rec(index + 1, edges, offset + tree.number_of_nodes())

    yield from rec(0, [], 0)


def _partitions(total: int, minimum: int = 1) -> Any:
    if total == 0:
        yield ()
        return
    for first in range(minimum, total + 1):
        for rest in _partitions(total - first, first):
            yield (first,) + rest


def _theta_graphs(n: int, m: int) -> Any:
    """Theta graphs: two branch vertices joined by three paths."""
    # Paths of internal lengths a, b, c >= 0, at least two positive? 
    # Standard theta has three paths of length at least 1, with at most one of length 1
    # if we want a simple graph. Include the triple bundle as a multigraph theta.
    if n < 2:
        return
    # internal vertices = n-2, edges = n+1 for a theta on n vertices? 
    # Three paths with lengths l1+l2+l3 = m, internal vertices (l1-1)+(l2-1)+(l3-1) = n-2
    # so m - 3 = n - 2, hence m = n + 1.
    if m != n + 1:
        return
    internals = n - 2
    for lengths in _three_parts(m, internals):
        yield _theta_from_lengths(lengths)


def _three_parts(edges: int, internals: int) -> Any:
    for a in range(1, edges - 1):
        for b in range(1, edges - a):
            c = edges - a - b
            if c < 1:
                continue
            if (a - 1) + (b - 1) + (c - 1) != internals:
                continue
            if a <= b <= c:
                yield (a, b, c)


def _theta_from_lengths(lengths: tuple[int, int, int]) -> Multigraph:
    graph = Multigraph([0, 1])
    next_vertex = 2
    for length in lengths:
        if length == 1:
            graph.add_edge(0, 1)
            continue
        previous = 0
        for _ in range(length - 1):
            graph.add_edge(previous, next_vertex)
            previous = next_vertex
            next_vertex += 1
        graph.add_edge(previous, 1)
    return graph


def _connected_multigraphs(n: int, m: int) -> Any:
    """Generate connected multigraphs with n labelled vertices, then unique by key."""
    if n <= 0:
        return
    if n == 1:
        if m >= 0:
            yield Multigraph([0], [(0, 0)] * m)
        return
    slots = [(i, j) for i in range(n) for j in range(i, n)]
    seen: set[Any] = set()
    # Stars-and-bars enumeration of multiplicities. Guard the raw count.
    slot_count = len(slots)
    if _multichoose(slot_count, m) > 400000:
        # Fall back to simple graphs plus a bounded number of extra parallel edges.
        yield from _bounded_multigraphs(n, m, seen)
        return
    for combo in combinations_with_replacement(range(slot_count), m):
        multiplicities = [0] * slot_count
        for index in combo:
            multiplicities[index] += 1
        edges = []
        for slot, count in zip(slots, multiplicities):
            edges.extend([slot] * count)
        graph = Multigraph(range(n), edges)
        if graph.component_count() != 1:
            continue
        key = canonical_key(graph)
        if key in seen:
            continue
        seen.add(key)
        yield graph


def _bounded_multigraphs(n: int, m: int, seen: set[Any]) -> Any:
    simple_max = n * (n - 1) // 2
    for extra_loops in range(0, m + 1):
        remaining = m - extra_loops
        if remaining > simple_max + remaining:
            continue
        # Place `remaining` non-loop edges with multiplicity, preferring simple support.
        for graph in _connected_simple_graphs(n, min(remaining, simple_max)):
            leftover = remaining - graph.size()
            if leftover < 0:
                continue
            if leftover == 0 and extra_loops == 0:
                candidate = graph
            else:
                candidate = _add_extras(graph, leftover, extra_loops)
                if candidate is None:
                    continue
            if candidate.component_count() != 1 or candidate.size() != m:
                continue
            key = canonical_key(candidate)
            if key in seen:
                continue
            seen.add(key)
            yield candidate


def _add_extras(graph: Multigraph, parallel: int, loops: int) -> Multigraph | None:
    result = graph.copy()
    vertices = list(result.vertices)
    for _ in range(loops):
        result.add_edge(vertices[0], vertices[0])
    # Add parallel copies on existing edges first.
    base_edges = [(u, v) for u, v in result.edges if u != v]
    if parallel and not base_edges:
        return None
    for index in range(parallel):
        u, v = base_edges[index % len(base_edges)]
        result.add_edge(u, v)
    return result


def _connected_simple_graphs(n: int, m: int) -> Any:
    if m < n - 1 or m > n * (n - 1) // 2:
        return
    if n <= 7:
        for graph in nx.graph_atlas_g():
            if graph.order() == n and graph.size() == m and nx.is_connected(graph):
                yield from_networkx(graph)
        return
    possible: list[Any] = list(combinations_with_replacement([], 0))
    edges = list(nx.complete_graph(n).edges())
    from itertools import combinations

    seen = set()
    for chosen in combinations(edges, m):
        graph = Multigraph(range(n), chosen)
        if graph.component_count() != 1:
            continue
        key = canonical_key(graph)
        if key in seen:
            continue
        seen.add(key)
        yield graph


def _multichoose(slots: int, m: int) -> int:
    if m < 0:
        return 0
    # C(m + slots - 1, m)
    from math import comb

    return comb(m + slots - 1, m)
