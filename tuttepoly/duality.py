"""Planar duality check for the Tutte polynomial."""

from __future__ import annotations

import networkx as nx

from tuttepoly.compute import tutte_polynomial
from tuttepoly.graph import Multigraph, from_networkx, to_networkx
from tuttepoly.poly import TuttePolynomial


def planar_dual(graph) -> nx.MultiGraph:
    """Return a combinatorial dual of a planar undirected graph.

    The dual is built from a planar embedding. Each face becomes a vertex, and
    each primal edge becomes a dual edge joining the faces on its two sides.
    A bridge lies on one face and becomes a dual loop.

    Raises
    ------
    ValueError
        If the graph is not planar, or if NetworkX cannot embed it.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    primal = to_networkx(internal, multigraph=True)
    # Planarity algorithms in NetworkX expect a simple graph for the embedding
    # check. Parallel edges and loops are planar precisely when the underlying
    # simple graph is planar, except that a loop is always planar.
    simple = nx.Graph()
    simple.add_nodes_from(primal.nodes())
    for u, v in primal.edges():
        if u != v:
            simple.add_edge(u, v)
    if simple.number_of_edges() == 0:
        dual = nx.MultiGraph()
        dual.add_node(0)
        for _ in range(internal.loop_count()):
            dual.add_edge(0, 0)
        return dual
    planar, embedding = nx.check_planarity(simple, counterexample=False)
    if not planar:
        raise ValueError("graph is not planar")
    return _dual_from_embedding(internal, embedding)


def check_duality(graph, algorithm: str = "deletion") -> bool:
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
    dual = planar_dual(graph)
    dual_tutte = tutte_polynomial(dual, algorithm=algorithm)
    return dual_tutte == tutte.swap_variables()


def _dual_from_embedding(graph: Multigraph, embedding) -> nx.MultiGraph:
    """Trace faces of a simple embedding, then lift parallel edges and loops."""
    # Use the underlying simple graph for face tracing, then add a dual edge
    # for every primal copy, including loops.
    half_edges = []
    for u, v in graph.edges:
        if u == v:
            continue
        half_edges.append((u, v))
        half_edges.append((v, u))

    def next_half(u, v):
        order = list(embedding.neighbors_cw_order(v))
        if u not in order:
            raise ValueError("embedding is missing a primal edge")
        index = order.index(u)
        successor = order[(index - 1) % len(order)]
        return (v, successor)

    unused = set(half_edges)
    faces: list[list[tuple]] = []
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
    # Map each directed simple edge to the face that contains it.
    face_of: dict[tuple, int] = {}
    for face_index, face in enumerate(faces):
        for directed in face:
            face_of[directed] = face_index

    for u, v in graph.edges:
        if u == v:
            # A loop bounds a face of its own in the combinatorial dual only
            # after the loop is inserted. Treat each loop as a dual bridge
            # incident with a new face, which is equivalent to a dual loop on
            # the unique face of a one-vertex graph and, in general, as an
            # edge from the incident face to a new face.
            new_face = dual.number_of_nodes()
            dual.add_node(new_face)
            incident = _face_incident_to_vertex(faces, u)
            dual.add_edge(incident, new_face)
            continue
        left = face_of[(u, v)]
        right = face_of[(v, u)]
        dual.add_edge(left, right)
    return dual


def _face_incident_to_vertex(faces, vertex) -> int:
    for index, face in enumerate(faces):
        if any(vertex in directed for directed in face):
            return index
    return 0
