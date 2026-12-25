"""JSON, graph6, and sparse6 serialization."""

from __future__ import annotations
from typing import Any

import json

import networkx as nx

from tuttepoly.graph import Multigraph, from_networkx, to_networkx
from tuttepoly.poly import TuttePolynomial, parse_polynomial


def graph_to_json(graph: Any) -> dict[Any, Any]:
    """Return a JSON-ready record for a graph.

    The record stores vertex labels and one pair per edge, including loops
    and parallel edges.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    return {
        "vertices": [_json_label(vertex) for vertex in internal.vertices],
        "edges": [[_json_label(u), _json_label(v)] for u, v in internal.edges],
    }


def graph_from_json(data: Any) -> nx.MultiGraph:
    """Rebuild a multigraph from :func:`graph_to_json` output or a JSON string."""
    if isinstance(data, str):
        data = json.loads(data)
    if not isinstance(data, dict) or "vertices" not in data or "edges" not in data:
        raise ValueError("graph JSON must contain vertices and edges")
    graph = nx.MultiGraph()
    graph.add_nodes_from(data["vertices"])
    for edge in data["edges"]:
        if not isinstance(edge, (list, tuple)) or len(edge) != 2:
            raise ValueError("each edge must be a pair")
        graph.add_edge(edge[0], edge[1])
    return graph


def polynomial_to_json(polynomial: Any) -> dict[Any, Any]:
    """Return a JSON-ready coefficient record for a Tutte polynomial."""
    tutte = parse_polynomial(polynomial)
    coefficients = [
        [i, j, coeff] for (i, j), coeff in sorted(tutte.table().items())
    ]
    return {"coefficients": coefficients}


def polynomial_from_json(data: Any) -> TuttePolynomial:
    """Rebuild a Tutte polynomial from :func:`polynomial_to_json` output."""
    if isinstance(data, str):
        data = json.loads(data)
    if not isinstance(data, dict) or "coefficients" not in data:
        raise ValueError("polynomial JSON must contain coefficients")
    table = {}
    for item in data["coefficients"]:
        if not isinstance(item, (list, tuple)) or len(item) != 3:
            raise ValueError("each coefficient must be a triple (i, j, value)")
        table[(int(item[0]), int(item[1]))] = int(item[2])
    return TuttePolynomial(table)


def to_graph6(graph: Any) -> str:
    """Encode a simple graph in graph6 format.

    Raises
    ------
    ValueError
        If the graph has a loop or a parallel edge.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    if internal.loop_count():
        raise ValueError("graph6 does not support loops")
    seen = set()
    for u, v in internal.edges:
        key = (u, v) if _label_leq(u, v) else (v, u)
        if key in seen:
            raise ValueError("graph6 does not support parallel edges")
        seen.add(key)
    relabelled, _order = _consecutive(internal)
    simple = nx.Graph()
    simple.add_nodes_from(relabelled.vertices)
    simple.add_edges_from(relabelled.edges)
    return str(nx.to_graph6_bytes(simple, header=False).decode("ascii").strip())


def from_graph6(text: str) -> nx.Graph:
    """Decode one graph6 string into a simple graph."""
    data = text.strip()
    if not data:
        raise ValueError("invalid graph6 string")
    try:
        return nx.from_graph6_bytes(data.encode("ascii"))
    except Exception as exc:
        raise ValueError(f"invalid graph6 string: {exc}") from exc


def to_sparse6(graph: Any) -> str:
    """Encode an undirected multigraph, with loops, in sparse6 format."""
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    relabelled, _order = _consecutive(internal)
    multi = nx.MultiGraph()
    multi.add_nodes_from(relabelled.vertices)
    multi.add_edges_from(relabelled.edges)
    return str(nx.to_sparse6_bytes(multi, header=False).decode("ascii").strip())


def from_sparse6(text: str) -> nx.MultiGraph:
    """Decode one sparse6 string into a multigraph."""
    data = text.strip()
    if not data:
        raise ValueError("invalid sparse6 string")
    try:
        graph = nx.from_sparse6_bytes(data.encode("ascii"))
    except Exception as exc:
        raise ValueError(f"invalid sparse6 string: {exc}") from exc
    if not isinstance(graph, nx.MultiGraph):
        converted = nx.MultiGraph()
        converted.add_nodes_from(graph.nodes())
        converted.add_edges_from(graph.edges())
        return converted
    return graph


def _json_label(vertex: Any) -> Any:
    if isinstance(vertex, (str, int, float, bool)) or vertex is None:
        return vertex
    return str(vertex)


def _label_leq(u: Any, v: Any) -> bool:
    try:
        return bool(u <= v)
    except TypeError:
        return str(u) <= str(v)


def _consecutive(graph: Multigraph) -> Any:
    order = list(graph.vertices)
    mapping = {vertex: index for index, vertex in enumerate(order)}
    edges = [(mapping[u], mapping[v]) for u, v in graph.edges]
    return Multigraph(range(len(order)), edges), order


def _encode_n(n: int) -> str:
    if n <= 62:
        return chr(n + 63)
    if n <= 258047:
        return chr(126) + _encode_bits(_int_bits(n, 18))
    raise ValueError("graph is too large for this encoder")


def _decode_n(data: str, offset: int) -> tuple[int, int]:
    if offset >= len(data):
        raise ValueError("truncated graph encoding")
    value = ord(data[offset]) - 63
    if value < 0 or value > 63:
        raise ValueError("invalid graph encoding")
    if value <= 62:
        return value, offset + 1
    bits = _decode_bits(data[offset + 1 :], 18)
    return _bits_int(bits), offset + 1 + (18 + 5) // 6


def _encode_bits(bits: list[int], pad_ones: bool = False) -> str:
    padded = list(bits)
    while len(padded) % 6:
        padded.append(1 if pad_ones else 0)
    chars = []
    for start in range(0, len(padded), 6):
        chars.append(chr(_bits_int(padded[start : start + 6]) + 63))
    return "".join(chars)


def _decode_bits(data: str, count: int) -> list[int]:
    bits = _decode_bits_all(data)
    if len(bits) < count:
        raise ValueError("truncated graph encoding")
    return bits[:count]


def _decode_bits_all(data: str) -> list[int]:
    bits: list[int] = []
    for char in data:
        value = ord(char) - 63
        if value < 0 or value > 63:
            raise ValueError("invalid graph encoding")
        bits.extend(_int_bits(value, 6))
    return bits


def _int_bits(value: int, width: int) -> list[int]:
    return [(value >> shift) & 1 for shift in range(width - 1, -1, -1)]


def _bits_int(bits: list[int]) -> int:
    value = 0
    for bit in bits:
        value = (value << 1) | bit
    return value
