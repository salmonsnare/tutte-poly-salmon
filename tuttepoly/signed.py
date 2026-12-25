"""Kauffman Tutte polynomial of a signed graph."""
from __future__ import annotations
from typing import Any
from collections.abc import Mapping, Sequence
import sympy as sp
from tuttepoly.graph import Multigraph, from_networkx
A, B, D = sp.symbols('A B d')
X = A + B * D
Y = A * D + B

def signed_tutte_polynomial(graph: Any, signs: Any) -> sp.Expr:
    """Return Kauffman's polynomial ``Q[G](A, B, d)`` of a signed graph.

    Parameters
    ----------
    graph :
        NetworkX graph or multigraph, or :class:`~tuttepoly.graph.Multigraph`.
    signs :
        Sign of each edge, ``+1`` or ``-1``. A sequence follows the edge
        order of the graph. Parallel edges may have different signs. A
        mapping is accepted when every parallel copy of an edge pair has the
        same sign; keys may be endpoint pairs.

    Returns
    -------
    sympy expression
        Polynomial in ``A``, ``B``, and ``d``.

    Notes
    -----
    If every sign is positive, the Tutte polynomial is recovered by the
    substitution of Kauffman, Proposition 4.2. Set ``B = 1``,
    ``A = v / sqrt(q)``, and ``d = sqrt(q)``. Then the dichromatic
    polynomial satisfies ``Z_G(q, v) = q**((n + k) / 2) * Q``. With
    ``v = y - 1`` and ``q = (x - 1) * (y - 1)``,

    ``T_G(x, y) = Z_G(q, v) / ((x - 1)**k * (y - 1)**n)``.

    Isolated vertices contribute factors of ``d`` through the disjoint-union
    rule ``Q[G1 union G2] = d * Q[G1] * Q[G2]``.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    signed_edges = _signed_edges(internal, signs)
    return sp.expand(_q_polynomial(internal.vertices, signed_edges))

def tutte_from_positive_signed(polynomial: Any, vertices: int, components: int) -> sp.Expr:
    """Recover the Tutte polynomial from an all-positive signed polynomial."""
    x, y = sp.symbols('x y')
    q = (x - 1) * (y - 1)
    v = y - 1
    sqrt_q = sp.sqrt(q)
    specialized = polynomial.subs({B: 1, A: v / sqrt_q, D: sqrt_q})
    dichromatic = sp.simplify(q ** sp.Rational(vertices + components, 2) * specialized)
    tutte = sp.simplify(dichromatic / ((x - 1) ** components * (y - 1) ** vertices))
    return sp.expand(sp.powsimp(tutte))

def _signed_edges(graph: Multigraph, signs: Any) -> list[tuple[object, object, int]]:
    edges = list(graph.edges)
    if isinstance(signs, Mapping):
        result = []
        for u, v in edges:
            sign = _lookup_sign(signs, u, v)
            result.append((u, v, sign))
        return result
    if isinstance(signs, Sequence) and (not isinstance(signs, (str, bytes))):
        if len(signs) != len(edges):
            raise ValueError('each edge needs a sign')
        result = []
        for (u, v), sign in zip(edges, signs):
            result.append((u, v, _check_sign(sign)))
        return result
    raise ValueError('signs must map each edge to +1 or -1')

def _lookup_sign(signs: Mapping[Any, Any], u: Any, v: Any) -> int:
    for key in ((u, v), (v, u), frozenset((u, v)) if u != v else frozenset((u,))):
        if key in signs:
            return _check_sign(signs[key])
    raise ValueError('missing sign for an edge')

def _check_sign(sign: Any) -> int:
    if sign not in (1, -1, '+1', '-1'):
        raise ValueError('edge signs must be +1 or -1')
    return 1 if sign in (1, '+1') else -1

def _q_polynomial(vertices: Any, edges: Any) -> sp.Expr:
    vertices = tuple(vertices)
    if not edges:
        if not vertices:
            return sp.Integer(1)
        return D ** (len(vertices) - 1)
    components = _components(vertices, edges)
    if len(components) > 1:
        result = D ** (len(components) - 1)
        for component_vertices, component_edges in components:
            result *= _q_polynomial(component_vertices, component_edges)
        return sp.expand(result)
    ordinary = _ordinary_edge(vertices, edges)
    if ordinary is None:
        positive_isthmus = 0
        negative_isthmus = 0
        positive_loops = 0
        negative_loops = 0
        for u, v, sign in edges:
            if u == v:
                if sign > 0:
                    positive_loops += 1
                else:
                    negative_loops += 1
            elif sign > 0:
                positive_isthmus += 1
            else:
                negative_isthmus += 1
        return sp.expand(X ** (positive_isthmus + negative_loops) * Y ** (negative_isthmus + positive_loops))
    index, sign = ordinary
    deleted = edges[:index] + edges[index + 1:]
    contracted_vertices, contracted_edges = _contract(vertices, edges, index)
    deleted_value = _q_polynomial(vertices, deleted)
    contracted_value = _q_polynomial(contracted_vertices, contracted_edges)
    if sign > 0:
        return sp.expand(B * deleted_value + A * contracted_value)
    return sp.expand(A * deleted_value + B * contracted_value)

def _ordinary_edge(vertices: Any, edges: Any) -> Any:
    for index, (u, v, sign) in enumerate(edges):
        if u == v:
            continue
        if not _is_bridge(vertices, edges, index):
            return (index, sign)
    return None

def _is_bridge(vertices: Any, edges: Any, index: Any) -> bool:
    u, v, _sign = edges[index]
    if u == v:
        return False
    remaining = edges[:index] + edges[index + 1:]
    before = len(_components(vertices, edges))
    after = len(_components(vertices, remaining))
    return after > before

def _components(vertices: Any, edges: Any) -> Any:
    parent = {vertex: vertex for vertex in vertices}

    def find(vertex: Any) -> Any:
        while parent[vertex] != vertex:
            parent[vertex] = parent[parent[vertex]]
            vertex = parent[vertex]
        return vertex
    for u, v, _sign in edges:
        ru, rv = (find(u), find(v))
        if ru != rv:
            parent[rv] = ru
    groups: dict[object, list[Any]] = {}
    for vertex in vertices:
        groups.setdefault(find(vertex), []).append(vertex)
    result = []
    for root, members in groups.items():
        member_set = set(members)
        component_edges = [edge for edge in edges if edge[0] in member_set and edge[1] in member_set]
        result.append((tuple(members), component_edges))
    return result

def _contract(vertices: Any, edges: Any, index: Any) -> Any:
    u, v, _sign = edges[index]
    kept = tuple((vertex for vertex in vertices if vertex != v))
    contracted = []
    for position, (a, b, sign) in enumerate(edges):
        if position == index:
            continue
        aa = u if a == v else a
        bb = u if b == v else b
        contracted.append((aa, bb, sign))
    return (kept, contracted)
