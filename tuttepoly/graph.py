"""Finite undirected multigraphs with loops and parallel edges."""

from __future__ import annotations

from collections import defaultdict
from typing import Any, Hashable, Iterable, Iterator

import networkx as nx


class Multigraph:
    """Undirected multigraph that may contain loops and parallel edges.

    Vertices are hashable labels. Edges are stored as an unordered list of
    endpoint pairs. Isolated vertices are retained.

    Parameters
    ----------
    vertices : iterable of hashable, optional
        Vertex labels. Endpoints that appear only in ``edges`` are added.
    edges : iterable of pairs, optional
        Each pair ``(u, v)`` is one edge. A loop is a pair with equal ends.
    """

    def __init__(
        self,
        vertices: Iterable[Hashable] | None = None,
        edges: Iterable[tuple[Hashable, Hashable]] | None = None,
    ) -> None:
        self._vertices: list[Hashable] = []
        self._index: dict[Hashable, int] = {}
        self._edges: list[tuple[Hashable, Hashable]] = []
        if vertices is not None:
            for vertex in vertices:
                self.add_vertex(vertex)
        if edges is not None:
            for u, v in edges:
                self.add_edge(u, v)

    def add_vertex(self, vertex: Hashable) -> None:
        """Add ``vertex`` if it is not already present."""
        if vertex not in self._index:
            self._index[vertex] = len(self._vertices)
            self._vertices.append(vertex)

    def add_edge(self, u: Hashable, v: Hashable) -> None:
        """Add one edge with endpoints ``u`` and ``v``."""
        self.add_vertex(u)
        self.add_vertex(v)
        self._edges.append((u, v))

    @property
    def vertices(self) -> tuple[Hashable, ...]:
        """Vertex labels in insertion order."""
        return tuple(self._vertices)

    @property
    def edges(self) -> tuple[tuple[Hashable, Hashable], ...]:
        """Edges as endpoint pairs, including loops and parallel copies."""
        return tuple(self._edges)

    def order(self) -> int:
        """Number of vertices."""
        return len(self._vertices)

    def size(self) -> int:
        """Number of edges, counting multiplicity and loops."""
        return len(self._edges)

    def copy(self) -> Multigraph:
        """Return an independent copy."""
        return Multigraph(self._vertices, self._edges)

    def degree(self, vertex: Hashable) -> int:
        """Degree of ``vertex``, with each loop counted twice."""
        deg = 0
        for u, v in self._edges:
            if u == vertex:
                deg += 1
            if v == vertex:
                deg += 1
        return deg

    def loop_count(self) -> int:
        """Number of loops."""
        return sum(1 for u, v in self._edges if u == v)

    def multiplicity(self, u: Hashable, v: Hashable) -> int:
        """Number of edges with endpoints ``u`` and ``v``."""
        if u == v:
            return sum(1 for a, b in self._edges if a == u and b == u)
        return sum(1 for a, b in self._edges if {a, b} == {u, v})

    def without_isolates(self) -> Multigraph:
        """Return a copy with isolated vertices removed."""
        used = set()
        for u, v in self._edges:
            used.add(u)
            used.add(v)
        kept = [vertex for vertex in self._vertices if vertex in used]
        return Multigraph(kept, self._edges)

    def adjacency(self) -> dict[Hashable, list[Hashable]]:
        """Adjacency lists with parallel edges repeated and each loop listed twice."""
        adj: dict[Hashable, list[Hashable]] = {vertex: [] for vertex in self._vertices}
        for u, v in self._edges:
            adj[u].append(v)
            if u != v:
                adj[v].append(u)
            else:
                adj[u].append(u)
        return adj

    def connected_components(self) -> list[list[Hashable]]:
        """Connected components as lists of vertices."""
        adj = self.adjacency()
        seen: set[Hashable] = set()
        components: list[list[Hashable]] = []
        for start in self._vertices:
            if start in seen:
                continue
            stack = [start]
            seen.add(start)
            component = []
            while stack:
                vertex = stack.pop()
                component.append(vertex)
                for neighbour in adj[vertex]:
                    if neighbour not in seen:
                        seen.add(neighbour)
                        stack.append(neighbour)
            components.append(component)
        return components

    def component_count(self) -> int:
        """Number of connected components, including isolated vertices."""
        if not self._vertices:
            return 0
        return len(self.connected_components())

    def rank(self) -> int:
        """Graphic-matroid rank ``n - k``."""
        if not self._vertices:
            return 0
        return self.order() - self.component_count()

    def induced(self, vertices: Iterable[Hashable]) -> Multigraph:
        """Induced subgraph, keeping every edge whose ends both lie in ``vertices``."""
        keep = set(vertices)
        edges = [(u, v) for u, v in self._edges if u in keep and v in keep]
        return Multigraph([vertex for vertex in self._vertices if vertex in keep], edges)

    def delete_edge_once(self, u: Hashable, v: Hashable) -> Multigraph:
        """Delete one copy of the edge ``(u, v)``."""
        graph = Multigraph(self._vertices)
        removed = False
        for a, b in self._edges:
            if not removed and _same_edge(a, b, u, v):
                removed = True
                continue
            graph.add_edge(a, b)
        if not removed:
            raise ValueError(f"edge {(u, v)!r} is not present")
        return graph

    def delete_loops(self) -> tuple[Multigraph, int]:
        """Return the loopless graph and the number of loops removed."""
        loops = 0
        edges = []
        for u, v in self._edges:
            if u == v:
                loops += 1
            else:
                edges.append((u, v))
        return Multigraph(self._vertices, edges), loops

    def contract_edge(self, u: Hashable, v: Hashable) -> Multigraph:
        """Contract one non-loop edge ``(u, v)``, keeping loops and parallel edges.

        The surviving vertex is ``u``. The contracted edge itself is removed;
        any other edges between ``u`` and ``v`` become loops at ``u``.
        """
        if u == v:
            raise ValueError("cannot contract a loop")
        graph = Multigraph(vertex for vertex in self._vertices if vertex != v)
        removed = False
        for a, b in self._edges:
            if not removed and _same_edge(a, b, u, v):
                removed = True
                continue
            aa = u if a == v else a
            bb = u if b == v else b
            graph.add_edge(aa, bb)
        if not removed:
            raise ValueError(f"edge {(u, v)!r} is not present")
        return graph

    def is_bridge(self, u: Hashable, v: Hashable) -> bool:
        """Return True if the unique edge ``(u, v)`` is a bridge.

        Parallel edges are never bridges. A loop is never a bridge.
        """
        if u == v:
            return False
        if self.multiplicity(u, v) != 1:
            return False
        reduced = self.delete_edge_once(u, v)
        return reduced.component_count() > self.component_count()

    def bridges(self) -> list[tuple[Hashable, Hashable]]:
        """Bridge edges, each listed once."""
        seen: set[tuple[Hashable, Hashable]] = set()
        result = []
        for u, v in self._edges:
            key = _undirected_key(u, v)
            if key in seen:
                continue
            seen.add(key)
            if self.is_bridge(u, v):
                result.append((u, v))
        return result

    def ordinary_edges(self) -> list[tuple[Hashable, Hashable]]:
        """One representative of each non-loop, non-bridge edge class."""
        seen: set[tuple[Hashable, Hashable]] = set()
        result = []
        for u, v in self._edges:
            if u == v:
                continue
            key = _undirected_key(u, v)
            if key in seen:
                continue
            seen.add(key)
            if not self.is_bridge(u, v):
                result.append((u, v))
        return result

    def blocks(self) -> list[Multigraph]:
        """Biconnected blocks as multigraphs.

        A bridge is a block with two vertices. Each loop is a block on its
        vertex. Isolated vertices are omitted.
        """
        if self.size() == 0:
            return []
        return _biconnected_blocks(self)

    def relabel_consecutive(self) -> tuple[Multigraph, dict[Hashable, int]]:
        """Relabel vertices to ``0 .. n-1`` in insertion order."""
        mapping = {vertex: index for index, vertex in enumerate(self._vertices)}
        edges = [(mapping[u], mapping[v]) for u, v in self._edges]
        return Multigraph(range(self.order()), edges), mapping


def _same_edge(a: Hashable, b: Hashable, u: Hashable, v: Hashable) -> bool:
    return (a == u and b == v) or (a == v and b == u)


def _undirected_key(u: Hashable, v: Hashable) -> tuple[Hashable, Hashable]:
    try:
        return (u, v) if u <= v else (v, u)  # type: ignore[operator]
    except TypeError:
        left, right = repr(u), repr(v)
        return (u, v) if left <= right else (v, u)


def _biconnected_blocks(graph: Multigraph) -> list[Multigraph]:
    """Block decomposition that keeps loops and parallel edges."""
    blocks: list[Multigraph] = []
    # Each loop is a block.
    nonloops: list[tuple[int, Hashable, Hashable]] = []
    for index, (u, v) in enumerate(graph.edges):
        if u == v:
            blocks.append(Multigraph([u], [(u, u)]))
        else:
            nonloops.append((index, u, v))

    adj: dict[Hashable, list[tuple[Hashable, int]]] = {vertex: [] for vertex in graph.vertices}
    for index, u, v in nonloops:
        adj[u].append((v, index))
        adj[v].append((u, index))

    disc: dict[Hashable, int] = {}
    low: dict[Hashable, int] = {}
    parent_edge: dict[Hashable, int] = {}
    time = 0
    edge_stack: list[int] = []
    edge_map = {index: (u, v) for index, u, v in nonloops}

    def flush(stop_edge: int) -> None:
        edges = []
        vertices: list[Hashable] = []
        seen: set[Hashable] = set()
        while edge_stack:
            index = edge_stack.pop()
            u, v = edge_map[index]
            edges.append((u, v))
            for vertex in (u, v):
                if vertex not in seen:
                    seen.add(vertex)
                    vertices.append(vertex)
            if index == stop_edge:
                break
        if edges:
            blocks.append(Multigraph(vertices, edges))

    def dfs(vertex: Hashable) -> None:
        nonlocal time
        time += 1
        disc[vertex] = low[vertex] = time
        for neighbour, edge_index in adj[vertex]:
            if edge_index == parent_edge.get(vertex):
                continue
            if neighbour not in disc:
                edge_stack.append(edge_index)
                parent_edge[neighbour] = edge_index
                dfs(neighbour)
                low[vertex] = min(low[vertex], low[neighbour])
                if low[neighbour] >= disc[vertex]:
                    flush(edge_index)
            elif disc[neighbour] < disc[vertex]:
                # Back edge, including a parallel copy of the parent edge.
                edge_stack.append(edge_index)
                low[vertex] = min(low[vertex], disc[neighbour])

    for start in graph.vertices:
        if start not in disc and any(True for _n, _e in adj[start]):
            parent_edge[start] = -1
            dfs(start)
    return blocks


def from_networkx(graph: nx.Graph) -> Multigraph:
    """Convert a NetworkX ``Graph`` or ``MultiGraph`` to a :class:`Multigraph`.

    Parameters
    ----------
    graph : networkx.Graph or networkx.MultiGraph
        Undirected input. Loops and parallel edges are preserved.

    Returns
    -------
    Multigraph

    Raises
    ------
    TypeError
        If ``graph`` is directed.
    """
    if graph.is_directed():
        raise TypeError("directed graphs are not supported")
    result = Multigraph(graph.nodes())
    for u, v in graph.edges():
        result.add_edge(u, v)
    return result


def to_networkx(graph: Multigraph, multigraph: bool = True) -> nx.Graph:
    """Convert a :class:`Multigraph` to NetworkX.

    Parameters
    ----------
    graph : Multigraph
        Internal graph.
    multigraph : bool, default True
        If True, return an ``nx.MultiGraph``. If False, return an ``nx.Graph``
        and reject parallel edges.

    Returns
    -------
    networkx.MultiGraph or networkx.Graph
    """
    if multigraph:
        result: nx.Graph = nx.MultiGraph()
        result.add_nodes_from(graph.vertices)
        result.add_edges_from(graph.edges)
        return result
    seen = set()
    for u, v in graph.edges:
        key = _undirected_key(u, v)
        if key in seen:
            raise ValueError("parallel edges cannot be stored in a simple Graph")
        seen.add(key)
    result = nx.Graph()
    result.add_nodes_from(graph.vertices)
    result.add_edges_from(graph.edges)
    return result


def canonical_key(graph: Multigraph, max_order: int = 11) -> tuple[Any, ...]:
    """Return an isomorphism-invariant key for memoization.

    Isolated vertices are dropped first, because they do not change the Tutte
    polynomial. For graphs with at most ``max_order`` vertices the key is the
    lexicographically least multiplicity matrix over individualizations of a
    Weisfeiler-Leman colouring. Larger graphs use the same search with a node
    budget; if the budget is exhausted the key falls back to a labelled
    encoding, which is still safe for memoization.
    """
    graph = graph.without_isolates().relabel_consecutive()[0]
    n = graph.order()
    if n == 0:
        return (0, ())
    matrix = _multiplicity_matrix(graph)
    encoded = _canonical_matrix(matrix, budget=20000 if n <= max_order else 2000)
    return (n, encoded)


def graphs_isomorphic(left: Multigraph, right: Multigraph) -> bool:
    """Return True if the two multigraphs are isomorphic, ignoring isolates."""
    return canonical_key(left) == canonical_key(right)


def _multiplicity_matrix(graph: Multigraph) -> list[list[int]]:
    n = graph.order()
    matrix = [[0] * n for _ in range(n)]
    for u, v in graph.edges:
        iu = u if isinstance(u, int) else int(str(u))
        iv = v if isinstance(v, int) else int(str(v))
        matrix[iu][iv] += 1
        if u != v:
            matrix[iv][iu] += 1
    return matrix


def _matrix_under(matrix: list[list[int]], order: list[int]) -> tuple[tuple[int, ...], ...]:
    return tuple(tuple(matrix[i][j] for j in order) for i in order)


def _wl_colors(matrix: list[list[int]]) -> list[int]:
    n = len(matrix)
    colors = [matrix[i][i] * 1000 + sum(matrix[i]) for i in range(n)]
    return _refine_colors(matrix, colors)


def _canonical_matrix(matrix: list[list[int]], budget: int) -> tuple[Any, ...]:
    n = len(matrix)
    colors = _wl_colors(matrix)
    best: tuple[tuple[int, ...], ...] | None = None
    nodes = 0
    exhausted = False

    def search(current: list[int]) -> None:
        nonlocal best, nodes, exhausted
        if exhausted:
            return
        nodes += 1
        if nodes > budget:
            exhausted = True
            return
        refined = _refine_colors(matrix, current)
        cells: dict[int, list[int]] = defaultdict(list)
        for index, color in enumerate(refined):
            cells[color].append(index)
        if all(len(cell) == 1 for cell in cells.values()):
            order = [cells[color][0] for color in sorted(cells)]
            encoded = _matrix_under(matrix, order)
            if best is None or encoded < best:
                best = encoded
            return
        target = min(color for color, cell in cells.items() if len(cell) > 1)
        for vertex in cells[target]:
            individualized = refined[:]
            individualized[vertex] = -1 - vertex
            search(individualized)

    search(colors)
    if best is not None and not exhausted:
        return best
    # Safe labelled fallback: insertion order after isolate removal.
    return ("labelled", _matrix_under(matrix, list(range(n))))


def _refine_colors(matrix: list[list[int]], colors: list[int]) -> list[int]:
    n = len(matrix)
    current = list(colors)
    for _ in range(n + 1):
        signatures = []
        for i in range(n):
            neigh = tuple(
                sorted((matrix[i][j], current[j]) for j in range(n) if matrix[i][j] and j != i)
            )
            signatures.append((current[i], matrix[i][i], neigh))
        ranked = {signature: rank for rank, signature in enumerate(sorted(set(signatures)))}
        updated = [ranked[signature] for signature in signatures]
        if updated == current:
            return updated
        current = updated
    return current


def iter_edges_unique(graph: Multigraph) -> Iterator[tuple[Hashable, Hashable, int]]:
    """Yield ``(u, v, multiplicity)`` for each undirected edge class."""
    seen: set[tuple[Hashable, Hashable]] = set()
    for u, v in graph.edges:
        key = _undirected_key(u, v)
        if key in seen:
            continue
        seen.add(key)
        yield u, v, graph.multiplicity(u, v)
