"""Bollobas-Riordan polynomial of a ribbon graph."""
from __future__ import annotations
from typing import Any
from collections.abc import Mapping, Sequence
from typing import Hashable
import sympy as sp
from tuttepoly.graph import Multigraph
_MAX_EDGES = 16

class RibbonGraph:
    """Ribbon graph given by edges, a rotation system, and optional edge signs.

    Parameters
    ----------
    edges :
        Endpoint pairs. Edge ``i`` is the pair ``edges[i]``. A loop repeats
        its vertex.
    rotation :
        Mapping from each vertex to the cyclic order of incident darts.
        Dart ``2*i`` is the end of edge ``i`` at ``edges[i][0]``, and dart
        ``2*i+1`` is the end at ``edges[i][1]``. A loop lists both of its
        darts.
    signs :
        Optional sequence of ``+1`` or ``-1``, one sign per edge. The default
        is positive, which describes an orientable embedding.
    vertices :
        Optional vertex labels. Every endpoint is included automatically.
    """

    def __init__(self, edges: Sequence[tuple[Hashable, Hashable]], rotation: Mapping[Hashable, Sequence[int]], signs: Sequence[int] | None=None, vertices: Sequence[Hashable] | None=None) -> None:
        self.edges: tuple[tuple[Hashable, Hashable], ...] = tuple(((u, v) for u, v in edges))
        labels: list[Hashable] = []
        seen: set[Hashable] = set()
        if vertices is not None:
            for vertex in vertices:
                if vertex not in seen:
                    labels.append(vertex)
                    seen.add(vertex)
        for u, v in self.edges:
            for vertex in (u, v):
                if vertex not in seen:
                    labels.append(vertex)
                    seen.add(vertex)
        self.vertices: tuple[Hashable, ...] = tuple(labels)
        if signs is None:
            self.signs: tuple[int, ...] = tuple((1 for _ in self.edges))
        else:
            if len(signs) != len(self.edges):
                raise ValueError('each edge needs one sign')
            checked = []
            for sign in signs:
                if sign not in (1, -1):
                    raise ValueError('edge signs must be +1 or -1')
                checked.append(int(sign))
            self.signs = tuple(checked)
        self.rotation = _validate_rotation(self.vertices, self.edges, rotation)

    def reversed_rotation(self) -> RibbonGraph:
        """Return the ribbon graph with every vertex rotation reversed."""
        rotation = {vertex: tuple(reversed(order)) for vertex, order in self.rotation.items()}
        return RibbonGraph(self.edges, rotation, self.signs, self.vertices)

    def underlying_multigraph(self) -> Multigraph:
        """Return the underlying multigraph, ignoring the embedding."""
        return Multigraph(self.vertices, self.edges)

def bollobas_riordan(graph: RibbonGraph, variables: Sequence[sp.Symbol] | None=None) -> sp.Expr:
    """Return the Bollobas-Riordan polynomial of a ribbon graph.

    The orientable polynomial is

    .. math::

        R_G(x, y, z) = \\sum_F x^{r(G)-r(F)} y^{n(F)}
        z^{k(F)-bc(F)+n(F)},

    where the sum is over spanning ribbon subgraphs ``F``, and ``bc(F)`` is
    the number of boundary components. If any edge is negative, the sum also
    carries a factor ``w**t(F)``, reduced by ``w**2 = w``. Here ``t(F)`` is
    0 when ``F`` is orientable and 1 otherwise.

    Change of variables. Substituting ``z = 1`` and ``w = 0`` gives the rank
    generating function. Replacing ``x`` by ``x - 1`` and ``y`` by ``y - 1``
    recovers the ordinary Tutte polynomial ``T(x, y)``. For a plane
    embedding the same substitution recovers the Tutte polynomial even
    before ``z`` is set to 1, because the exponent of ``z`` vanishes.

    Parameters
    ----------
    graph :
        Ribbon graph.
    variables :
        Optional symbols ``(x, y, z)`` or ``(x, y, z, w)``.

    Returns
    -------
    sympy expression
    """
    if not isinstance(graph, RibbonGraph):
        raise TypeError('bollobas_riordan expects a RibbonGraph')
    edge_count = len(graph.edges)
    if edge_count > _MAX_EDGES:
        raise ValueError(f'ribbon state sum is limited to {_MAX_EDGES} edges')
    if variables is None:
        x, y, z, w = sp.symbols('x y z w')
    else:
        symbols = tuple((sp.sympify(symbol) for symbol in variables))
        if len(symbols) == 3:
            x, y, z = symbols
            w = sp.symbols('w')
        elif len(symbols) == 4:
            x, y, z, w = symbols
        else:
            raise ValueError('variables must be (x, y, z) or (x, y, z, w)')
    rank_g = _rank(graph.vertices, graph.edges)
    total = sp.Integer(0)
    for mask in range(1 << edge_count):
        chosen = [index for index in range(edge_count) if mask & 1 << index]
        sub_edges = [graph.edges[index] for index in chosen]
        sub_signs = [graph.signs[index] for index in chosen]
        sub_rotation = _restrict_rotation(graph.rotation, chosen)
        rank_f = _rank(graph.vertices, sub_edges)
        nullity = len(chosen) - rank_f
        components = _component_count(graph.vertices, sub_edges)
        boundaries = _boundary_components(graph.vertices, sub_edges, sub_rotation, sub_signs)
        exponent = components - boundaries + nullity
        term = x ** (rank_g - rank_f) * y ** nullity * z ** exponent
        if any((sign < 0 for sign in graph.signs)):
            term *= w ** _nonorientable(graph.vertices, sub_edges, sub_signs, sub_rotation)
        total += term
    total = sp.expand(total)
    if any((sign < 0 for sign in graph.signs)):
        total = sp.reduced(total, [w ** 2 - w])[1]
        total = sp.expand(total)
    return total

def tutte_from_bollobas_riordan(polynomial: sp.Expr) -> sp.Expr:
    """Recover ``T(x, y)`` from a plane Bollobas-Riordan polynomial.

    The substitution is ``z = 1``, ``w = 0``, then ``x`` replaced by
    ``x - 1`` and ``y`` replaced by ``y - 1``.
    """
    x, y, z, w = sp.symbols('x y z w')
    specialized = sp.expand(polynomial.subs({z: 1, w: 0}))
    recovered = specialized.subs({x: x - 1, y: y - 1}, simultaneous=True)
    return sp.expand(recovered)

def plane_ribbon_graph(graph: Any) -> RibbonGraph:
    """Build a plane ribbon graph from a planar NetworkX graph.

    The rotation system is the clockwise neighbor order of a planar
    embedding computed by NetworkX.
    """
    import networkx as nx
    from tuttepoly.graph import from_networkx, to_networkx
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    primal = to_networkx(internal, multigraph=True)
    simple = nx.Graph()
    simple.add_nodes_from(primal.nodes())
    for u, v in primal.edges():
        if u != v:
            simple.add_edge(u, v)
    if simple.number_of_edges() == 0:
        rotation: dict[Any, list[Any]] = {vertex: [] for vertex in internal.vertices}
        edges = list(internal.edges)
        rotation = _loop_rotation(internal.vertices, edges)
        return RibbonGraph(edges, rotation, vertices=internal.vertices)
    planar, embedding = nx.check_planarity(simple, counterexample=False)
    if not planar:
        raise ValueError('graph is not planar')
    edges = list(internal.edges)
    rotation = _rotation_from_embedding(internal, edges, embedding)
    return RibbonGraph(edges, rotation, vertices=internal.vertices)

def _validate_rotation(vertices: Any, edges: Any, rotation: Any) -> dict[Hashable, tuple[int, ...]]:
    expected: dict[Hashable, list[int]] = {vertex: [] for vertex in vertices}
    for index, (u, v) in enumerate(edges):
        expected[u].append(2 * index)
        expected[v].append(2 * index + 1)
    result: dict[Hashable, tuple[int, ...]] = {}
    for vertex in vertices:
        if vertex not in rotation:
            if expected[vertex]:
                raise ValueError('rotation system omits an incident edge end')
            result[vertex] = ()
            continue
        order = tuple((int(dart) for dart in rotation[vertex]))
        if sorted(order) != sorted(expected[vertex]):
            raise ValueError('rotation system omits an incident edge end')
        result[vertex] = order
    extra = set(rotation) - set(vertices)
    if extra:
        raise ValueError('rotation system names an unknown vertex')
    return result

def _restrict_rotation(rotation: Any, chosen: list[int]) -> dict[Hashable, tuple[int, ...]]:
    remap = {}
    for new_index, old_index in enumerate(chosen):
        remap[2 * old_index] = 2 * new_index
        remap[2 * old_index + 1] = 2 * new_index + 1
    restricted = {}
    for vertex, order in rotation.items():
        restricted[vertex] = tuple((remap[dart] for dart in order if dart in remap))
    return restricted

def _rank(vertices: Any, edges: Any) -> int:
    return len(vertices) - _component_count(vertices, edges) if vertices else 0

def _component_count(vertices: Any, edges: Any) -> int:
    parent = {vertex: vertex for vertex in vertices}

    def find(vertex: Any) -> Any:
        while parent[vertex] != vertex:
            parent[vertex] = parent[parent[vertex]]
            vertex = parent[vertex]
        return vertex
    for u, v in edges:
        ru, rv = (find(u), find(v))
        if ru != rv:
            parent[rv] = ru
    return len({find(vertex) for vertex in vertices})

def _boundary_components(vertices: Any, edges: Any, rotation: Any, signs: Any) -> int:
    isolates = 0
    incident = {vertex: 0 for vertex in vertices}
    for u, v in edges:
        incident[u] += 1
        if v != u:
            incident[v] += 1
        else:
            incident[u] += 1
    for vertex in vertices:
        if incident[vertex] == 0:
            isolates += 1
    if not edges:
        return isolates
    dart_vertex = {}
    for index, (u, v) in enumerate(edges):
        dart_vertex[2 * index] = u
        dart_vertex[2 * index + 1] = v
    position = {}
    for vertex, order in rotation.items():
        for offset, dart in enumerate(order):
            position[dart] = (vertex, offset)

    def step(dart: int, side: int) -> tuple[int, int]:
        edge_index = dart // 2
        other = dart ^ 1
        arrived = 1 - side if signs[edge_index] < 0 else side
        vertex, offset = position[other]
        order = rotation[vertex]
        direction = -1 if arrived == 0 else 1
        nxt = order[(offset + direction) % len(order)]
        return (nxt, arrived)
    seen: set[tuple[int, int]] = set()
    walks = 0
    for dart in range(2 * len(edges)):
        for side in (0, 1):
            if (dart, side) in seen:
                continue
            walks += 1
            current = (dart, side)
            guard = 0
            while current not in seen:
                seen.add(current)
                current = step(*current)
                guard += 1
                if guard > 8 * len(edges) + 8:
                    raise RuntimeError('boundary walk did not close')
    if walks % 2:
        raise RuntimeError('boundary walk count is inconsistent')
    return walks // 2 + isolates

def _nonorientable(vertices: Any, edges: Any, signs: Any, rotation: Any) -> int:
    """Return 1 if the signed rotation system is non-orientable."""
    if not edges:
        return 0
    parent = {vertex: vertex for vertex in vertices}
    parity = {vertex: 0 for vertex in vertices}

    def find(vertex: Any) -> Any:
        if parent[vertex] != vertex:
            root, flip = find(parent[vertex])
            parent[vertex] = root
            parity[vertex] ^= flip
            return (root, parity[vertex])
        return (vertex, 0)

    def union(u: Any, v: Any, sign: Any) -> bool:
        ru, pu = find(u)
        rv, pv = find(v)
        required = 0 if sign > 0 else 1
        if ru == rv:
            return bool(pu ^ pv == required)
        parent[rv] = ru
        parity[rv] = pu ^ pv ^ required
        return True
    for (u, v), sign in zip(edges, signs):
        if not union(u, v, sign):
            return 1
    return 0

def _loop_rotation(vertices: Any, edges: Any) -> dict[Hashable, list[int]]:
    rotation: dict[Hashable, list[int]] = {vertex: [] for vertex in vertices}
    for index, (u, v) in enumerate(edges):
        rotation[u].append(2 * index)
        rotation[v].append(2 * index + 1)
    return rotation

def _rotation_from_embedding(graph: Multigraph, edges: Any, embedding: Any) -> dict[Hashable, list[int]]:
    """Convert a NetworkX embedding into dart rotations, inserting loops and parallels."""
    unused = list(range(len(edges)))
    rotation: dict[Hashable, list[int]] = {vertex: [] for vertex in graph.vertices}
    neighbor_darts: dict[Hashable, dict[Hashable, list[int]]] = {vertex: {} for vertex in graph.vertices}
    for index, (u, v) in enumerate(edges):
        neighbor_darts[u].setdefault(v, []).append(2 * index)
        neighbor_darts[v].setdefault(u, []).append(2 * index + 1)
    for vertex in graph.vertices:
        if vertex in embedding:
            order_neighbors = list(embedding.neighbors_cw_order(vertex))
        else:
            order_neighbors = []
        placed: set[int] = set()
        for neighbor in order_neighbors:
            bucket = neighbor_darts[vertex].get(neighbor, [])
            for dart in bucket:
                if dart not in placed:
                    rotation[vertex].append(dart)
                    placed.add(dart)
        for darts in neighbor_darts[vertex].values():
            for dart in darts:
                if dart not in placed:
                    rotation[vertex].append(dart)
                    placed.add(dart)
    return rotation
