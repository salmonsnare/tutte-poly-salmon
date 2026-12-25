"""Planar duality check for the Tutte polynomial."""
from __future__ import annotations
from typing import Any
import networkx as nx
from tuttepoly.compute import tutte_polynomial
from tuttepoly.graph import Multigraph, from_networkx, graphs_isomorphic, to_networkx
from tuttepoly.poly import TuttePolynomial

def planar_dual(graph: Any, embedding: Any=None) -> nx.MultiGraph:
    """Return a combinatorial dual of a planar undirected graph.

    The dual is built from a planar embedding. Each face becomes a vertex, and
    each primal edge becomes a dual edge joining the faces on its two sides.
    A bridge lies on one face and becomes a dual loop.

    Parameters
    ----------
    graph :
        Planar NetworkX graph or :class:`~tuttepoly.graph.Multigraph`.
    embedding :
        Optional rotation system. A mapping sends each vertex to the cyclic
        order of its neighbors. A NetworkX planar embedding is also accepted.
        If omitted, NetworkX chooses a planar embedding.

    Raises
    ------
    ValueError
        If the graph is not planar, if NetworkX cannot embed it, or if the
        supplied rotation system does not match the graph.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    primal = to_networkx(internal, multigraph=True)
    simple = nx.Graph()
    simple.add_nodes_from(primal.nodes())
    for u, v in primal.edges():
        if u != v:
            simple.add_edge(u, v)
    if simple.number_of_edges() == 0:
        if embedding is not None:
            _rotation_embedding(internal, embedding)
        dual = nx.MultiGraph()
        dual.add_node(0)
        for _ in range(internal.loop_count()):
            dual.add_edge(0, 0)
        return dual
    if embedding is None:
        planar, embedding = nx.check_planarity(simple, counterexample=False)
        if not planar:
            raise ValueError('graph is not planar')
    else:
        planar, _chosen = nx.check_planarity(simple, counterexample=False)
        if not planar:
            raise ValueError('graph is not planar')
        embedding = _rotation_embedding(internal, embedding)
    return _dual_from_embedding(internal, embedding)

def is_self_dual(graph: Any, embedding: Any=None) -> bool:
    """Return True if a plane graph is isomorphic to its dual.

    The comparison ignores isolated vertices. The embedding is the rotation
    system used by :func:`planar_dual`.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    dual = planar_dual(internal, embedding=embedding)
    return graphs_isomorphic(internal.without_isolates(), from_networkx(dual).without_isolates())

def check_duality(graph: Any, algorithm: str='deletion', embedding: Any=None) -> bool:
    """Check ``T_{G*}(x, y) = T_G(y, x)`` for a planar graph.

    Parameters
    ----------
    graph :
        Planar NetworkX graph or :class:`~tuttepoly.graph.Multigraph`.
    algorithm : str, default ``"deletion"``
        Algorithm used for both polynomials.

    Returns
    -------
    bool
        True when the duality identity holds.

    Raises
    ------
    ValueError
        If the graph is not planar.
    """
    tutte = tutte_polynomial(graph, algorithm=algorithm)
    dual = planar_dual(graph, embedding=embedding)
    dual_tutte = tutte_polynomial(dual, algorithm=algorithm)
    return dual_tutte == tutte.swap_variables()

class _RotationEmbedding:
    """Minimal embedding adapter with ``neighbors_cw_order``."""

    def __init__(self, rotation: dict[Any, Any]) -> None:
        self._rotation = rotation

    def neighbors_cw_order(self, vertex: Any) -> Any:
        if vertex not in self._rotation:
            raise ValueError('embedding is missing a primal edge')
        return list(self._rotation[vertex])

def _rotation_embedding(graph: Multigraph, embedding: Any) -> _RotationEmbedding:
    if hasattr(embedding, 'neighbors_cw_order'):
        rotation = {}
        for vertex in graph.vertices:
            try:
                rotation[vertex] = list(embedding.neighbors_cw_order(vertex))
            except Exception as exc:
                raise ValueError('embedding is not a rotation system of the graph') from exc
    elif isinstance(embedding, dict):
        rotation = {vertex: list(order) for vertex, order in embedding.items()}
    else:
        raise ValueError('embedding is not a rotation system of the graph')
    expected: dict[Any, Any] = {vertex: [] for vertex in graph.vertices}
    for u, v in graph.edges:
        if u == v:
            expected[u].extend([u, u])
        else:
            expected[u].append(v)
            expected[v].append(u)
    for vertex in graph.vertices:
        if vertex not in rotation:
            if expected[vertex]:
                raise ValueError('embedding is not a rotation system of the graph')
            rotation[vertex] = []
            continue
        if sorted(rotation[vertex], key=repr) != sorted(expected[vertex], key=repr):
            raise ValueError('embedding is not a rotation system of the graph')
    extra = set(rotation) - set(graph.vertices)
    if extra:
        raise ValueError('embedding is not a rotation system of the graph')
    return _RotationEmbedding(rotation)

def _dual_from_embedding(graph: Multigraph, embedding: Any) -> nx.MultiGraph:
    """Trace faces of a simple embedding, then lift parallel edges and loops."""
    half_edges = []
    for u, v in graph.edges:
        if u == v:
            continue
        half_edges.append((u, v))
        half_edges.append((v, u))

    def next_half(u: Any, v: Any) -> Any:
        order = list(embedding.neighbors_cw_order(v))
        if u not in order:
            raise ValueError('embedding is missing a primal edge')
        index = order.index(u)
        successor = order[(index - 1) % len(order)]
        return (v, successor)
    unused = set(half_edges)
    faces: list[list[tuple[Any, ...]]] = []
    while unused:
        start = next(iter(unused))
        face = []
        current = start
        while current in unused:
            unused.remove(current)
            face.append(current)
            current = next_half(*current)
        faces.append(face)
    dual = nx.MultiGraph()
    dual.add_nodes_from(range(len(faces)))
    face_of: dict[tuple[Any, ...], int] = {}
    for face_index, face in enumerate(faces):
        for directed in face:
            face_of[directed] = face_index
    for u, v in graph.edges:
        if u == v:
            new_face = dual.number_of_nodes()
            dual.add_node(new_face)
            incident = _face_incident_to_vertex(faces, u)
            dual.add_edge(incident, new_face)
            continue
        left = face_of[u, v]
        right = face_of[v, u]
        dual.add_edge(left, right)
    return dual

def _face_incident_to_vertex(faces: Any, vertex: Any) -> int:
    for index, face in enumerate(faces):
        if any((vertex in directed for directed in face)):
            return index
    return 0
