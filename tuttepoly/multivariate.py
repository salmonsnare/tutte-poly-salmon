"""Multivariate Tutte, or random-cluster, polynomial with edge weights."""

from __future__ import annotations
from typing import Any

import sympy as sp

from tuttepoly.graph import Multigraph, from_networkx


def multivariate_tutte(graph: Any, weights: Any=None, q: Any=None) -> Any:
    """Return the multivariate random-cluster partition function.

    .. math::

        Z_G(q, v) = \\sum_{A \\subseteq E}
        q^{k(A)} \\prod_{e \\in A} v_e.

    Parameters
    ----------
    graph :
        NetworkX graph or :class:`~tuttepoly.graph.Multigraph`.
    weights : mapping or sequence, optional
        Weight of each edge. A mapping may use endpoint pairs; parallel edges
        with different weights should be given as a sequence in edge order.
        If omitted, every edge has weight ``v``.
    q :
        Component weight. If omitted, ``q`` remains symbolic.

    Returns
    -------
    sympy expression
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    edge_weights = _edge_weights(internal, weights)
    q_symbol = sp.symbols("q") if q is None else sp.sympify(q)
    if internal.size() <= 16:
        value = _subset_sum(internal, edge_weights, q_symbol)
    else:
        value = _deletion(internal, edge_weights, q_symbol)
    return sp.expand(value)


def _edge_weights(graph: Multigraph, weights: Any) -> Any:
    v = sp.symbols("v")
    edges = list(graph.edges)
    if weights is None:
        return [v] * len(edges)
    if isinstance(weights, dict):
        assigned = []
        unused = dict(weights)
        for u, w in edges:
            key = (u, w)
            reverse = (w, u)
            if key in unused:
                assigned.append(sp.sympify(unused[key]))
            elif reverse in unused:
                assigned.append(sp.sympify(unused[reverse]))
            else:
                raise ValueError(f"missing weight for edge {(u, w)!r}")
        return assigned
    sequence = list(weights)
    if len(sequence) != len(edges):
        raise ValueError("weights must provide one value per edge")
    return [sp.sympify(value) for value in sequence]


def _subset_sum(graph: Multigraph, weights: Any, q: Any) -> Any:
    edges = list(graph.edges)
    total = 0
    m = len(edges)
    for mask in range(1 << m):
        chosen = []
        product = 1
        for index, edge in enumerate(edges):
            if mask & (1 << index):
                chosen.append(edge)
                product *= weights[index]
        components = Multigraph(graph.vertices, chosen).component_count()
        if graph.order() == 0:
            components = 0
        total += product * q ** components
    return total


def _deletion(graph: Multigraph, weights: Any, q: Any) -> Any:
    if graph.size() == 0:
        return q ** graph.order()
    u, v = graph.edges[0]
    weight = weights[0]
    deleted = graph.delete_edge_once(u, v)
    deleted_weights = weights[1:]
    without = _deletion(deleted, deleted_weights, q)
    if u == v:
        return sp.expand((1 + weight) * without)
    contracted = graph.contract_edge(u, v)
    # Contraction keeps every edge except the contracted copy, in the same order.
    contracted_weights = weights[1:]
    return sp.expand(without + weight * _deletion(contracted, contracted_weights, q))
