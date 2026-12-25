"""Floating-point random-cluster and Potts evaluations."""
from __future__ import annotations
from typing import Any
import math
from numbers import Real
import sympy as sp
from tuttepoly.graph import Multigraph, canonical_key, from_networkx
from tuttepoly.specialize import potts_partition, random_cluster_partition
NUMERIC_EDGE_LIMIT = 12
NUMERIC_RELATIVE_TOLERANCE = 1e-09

def random_cluster_numeric(graph: Any, q: Any, v: Any) -> float:
    """Return the random-cluster partition function as a Python float.

    Numeric inputs are required. Graphs with at most ``NUMERIC_EDGE_LIMIT``
    edges use the exact value converted to float. Larger graphs use
    deletion-contraction in floating point. On the documented test graphs
    the result agrees with the exact value to relative tolerance
    ``NUMERIC_RELATIVE_TOLERANCE``.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    q_value = _as_float(q, 'q')
    v_value = _as_float(v, 'v')
    if internal.size() <= NUMERIC_EDGE_LIMIT:
        exact = random_cluster_partition(internal, q_value, v_value)
        return float(exact)
    return float(_random_cluster_float(internal, q_value, v_value, {}))

def potts_numeric(graph: Any, q: Any, coupling: Any) -> float:
    """Return the Potts partition function as a Python float.

    ``coupling`` is the interaction ``K``, and the random-cluster parameter
    is ``exp(K) - 1``. The edge limit and tolerance are the same as for
    :func:`random_cluster_numeric`.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    q_value = _as_float(q, 'q')
    coupling_value = _as_float(coupling, 'coupling')
    if internal.size() <= NUMERIC_EDGE_LIMIT:
        exact = potts_partition(internal, q_value, coupling_value)
        return float(exact)
    v_value = math.exp(coupling_value) - 1.0
    return float(_random_cluster_float(internal, q_value, v_value, {}))

def _as_float(value: Any, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        if isinstance(value, sp.Basic) and value.is_number and value.is_real:
            return float(value)
        raise TypeError(f'{name} must be a real number')
    return float(value)

def _random_cluster_float(graph: Multigraph, q: float, v: float, cache: dict[Any, Any]) -> float:
    graph = graph.without_isolates()
    n = graph.order()
    if graph.size() == 0:
        return q ** graph.component_count() if n else 1.0
    key = canonical_key(graph)
    if key in cache:
        return float(cache[key])
    components = [component for component in graph.connected_components() if graph.induced(component).size() > 0]
    isolates = graph.component_count() - len([component for component in graph.connected_components() if graph.induced(component).order() > 0])
    pieces: list[Multigraph] = []
    isolated_vertices = 0
    for component in graph.connected_components():
        induced = graph.induced(component)
        if induced.size() == 0:
            isolated_vertices += induced.order()
        else:
            pieces.append(induced)
    if len(pieces) != 1 or isolated_vertices:
        result = q ** isolated_vertices
        for piece in pieces:
            result *= _random_cluster_float(piece, q, v, cache)
        cache[key] = result
        return result
    edge = _ordinary_or_any(graph)
    if edge is None:
        result = q ** graph.component_count()
        cache[key] = result
        return result
    u, v_end = edge
    deleted = graph.delete_edge_once(u, v_end)
    if u == v_end:
        result = (1.0 + v) * _random_cluster_float(deleted, q, v, cache)
        cache[key] = result
        return result
    contracted = graph.contract_edge(u, v_end)
    result = _random_cluster_float(deleted, q, v, cache) + v * _random_cluster_float(contracted, q, v, cache)
    cache[key] = result
    return result

def _ordinary_or_any(graph: Multigraph) -> Any:
    edges = graph.edges
    if not edges:
        return None
    return edges[0]
