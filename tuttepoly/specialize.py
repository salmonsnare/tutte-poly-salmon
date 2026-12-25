"""Specializations and numerical invariants of the Tutte polynomial."""

from __future__ import annotations
from typing import Any

import sympy as sp

from tuttepoly.graph import Multigraph, from_networkx
from tuttepoly.poly import TuttePolynomial, X, Y


def _as_graph(graph: Any) -> Multigraph:
    if isinstance(graph, Multigraph):
        return graph
    return from_networkx(graph)


def _tutte(graph: Any, algorithm: str = "deletion") -> TuttePolynomial:
    from tuttepoly.compute import tutte_polynomial

    return tutte_polynomial(graph, algorithm=algorithm)


def evaluate(graph: Any, x_value: Any, y_value: Any, algorithm: str = "deletion") -> Any:
    """Evaluate ``T_G(x_value, y_value)``.

    Parameters
    ----------
    graph :
        NetworkX graph or :class:`~tuttepoly.graph.Multigraph`.
    x_value, y_value :
        Evaluation point. Integers, rationals, and SymPy expressions are accepted.
    algorithm : str, default ``"deletion"``
        Algorithm used to compute the Tutte polynomial.

    Returns
    -------
    sympy expression
    """
    return _tutte(graph, algorithm=algorithm).evaluate(x_value, y_value)


def chromatic_polynomial(graph: Any, symbol: Any=None, algorithm: str = "deletion") -> Any:
    """Return the chromatic polynomial ``P_G(t)``.

    For a graph with ``n`` vertices and ``k`` connected components,

    .. math::

        P_G(t) = (-1)^{n-k} t^k T_G(1-t, 0).

    A graph with a loop has chromatic polynomial 0.
    """
    internal = _as_graph(graph)
    t = sp.symbols("t") if symbol is None else sp.sympify(symbol)
    if internal.loop_count():
        return sp.Integer(0)
    n = internal.order()
    k = internal.component_count() if n else 0
    tutte = _tutte(internal, algorithm=algorithm)
    value = tutte.expression.subs({X: 1 - t, Y: 0})
    return sp.expand(((-1) ** (n - k)) * t**k * value)


def flow_polynomial(graph: Any, symbol: Any=None, algorithm: str = "deletion") -> Any:
    """Return the nowhere-zero flow polynomial ``F_G(t)``.

    For a graph with ``n`` vertices, ``m`` edges, and ``k`` components,

    .. math::

        F_G(t) = (-1)^{m-n+k} T_G(0, 1-t).

    A graph with a bridge has flow polynomial 0.
    """
    internal = _as_graph(graph)
    t = sp.symbols("t") if symbol is None else sp.sympify(symbol)
    n = internal.order()
    m = internal.size()
    k = internal.component_count() if n else 0
    tutte = _tutte(internal, algorithm=algorithm)
    value = tutte.expression.subs({X: 0, Y: 1 - t})
    return sp.expand(((-1) ** (m - n + k)) * value)


def spanning_tree_count(graph: Any, algorithm: str = "deletion") -> int:
    """Number of spanning trees of a connected graph, else 0.

    For a connected graph this equals ``T_G(1, 1)``. A disconnected graph has
    no spanning tree.
    """
    internal = _as_graph(graph)
    if internal.order() == 0:
        return 1
    if internal.component_count() != 1:
        return 0
    return int(_tutte(internal, algorithm=algorithm).evaluate(1, 1))


def spanning_forest_count(graph: Any, algorithm: str = "deletion") -> int:
    """Number of spanning forests, equal to ``T_G(2, 1)``."""
    return int(_tutte(graph, algorithm=algorithm).evaluate(2, 1))


def connected_spanning_subgraph_count(graph: Any, algorithm: str = "deletion") -> int:
    """Number of connected spanning subgraphs.

    For a connected graph this equals ``T_G(1, 2)``. A disconnected graph
    returns 0.
    """
    internal = _as_graph(graph)
    if internal.order() == 0:
        return 1
    if internal.component_count() != 1:
        return 0
    return int(_tutte(internal, algorithm=algorithm).evaluate(1, 2))


def acyclic_orientation_count(graph: Any, algorithm: str = "deletion") -> int:
    """Number of acyclic orientations, equal to ``T_G(2, 0)``."""
    return int(_tutte(graph, algorithm=algorithm).evaluate(2, 0))


def reliability_polynomial(graph: Any, symbol: Any=None, algorithm: str = "deletion") -> Any:
    """All-terminal reliability polynomial.

    Each edge is retained independently with probability ``p``. The value is
    the probability that the retained subgraph has the same connected
    components as ``G``, equivalently that every component of ``G`` remains
    connected. For a connected graph with ``n`` vertices and ``m`` edges,

    .. math::

        R_G(p) = p^{n-1} (1-p)^{m-n+1} T_G(1, 1/(1-p)).

    The formula is applied componentwise through the Tutte polynomial. At
    ``p = 1`` the value is 1 when every component is considered, and the
    returned polynomial evaluates to that limit.
    """
    internal = _as_graph(graph)
    p = sp.symbols("p") if symbol is None else sp.sympify(symbol)
    n = internal.order()
    m = internal.size()
    k = internal.component_count() if n else 0
    if n == 0:
        return sp.Integer(1)
    tutte = _tutte(internal, algorithm=algorithm)
    # R = (1-p)^{m-n+k} p^{n-k} T(1, 1/(1-p)), for p != 1.
    substituted = tutte.expression.subs({X: 1, Y: 1 / (1 - p)})
    expression = (1 - p) ** (m - n + k) * p ** (n - k) * substituted
    return sp.factor(sp.together(sp.expand(expression)))


def random_cluster_partition(graph: Any, q: Any, v: Any, algorithm: str = "deletion") -> Any:
    """Fortuin-Kasteleyn random-cluster partition function ``Z_G(q, v)``.

    .. math::

        Z_G(q, v) = \\sum_{A \\subseteq E} v^{|A|} q^{k(A)},

    where ``k(A)`` is the number of connected components of ``(V, A)``.
    The Potts partition function is the same quantity with ``v = exp(K) - 1``.

    The Tutte relation used here is

    .. math::

        Z_G(q, v) = (x-1)^{k(G)} (y-1)^{n} T_G(x, y),
        \\quad y = v+1,\\quad x = 1 + q/v

    when ``v != 0``. If ``v = 0``, then ``Z_G(q, 0) = q^n``.
    """
    internal = _as_graph(graph)
    q = sp.sympify(q)
    v = sp.sympify(v)
    n = internal.order()
    k = internal.component_count() if n else 0
    if v == 0:
        return sp.simplify(q**n)
    tutte = _tutte(internal, algorithm=algorithm)
    x_value = 1 + q / v
    y_value = v + 1
    value = tutte.expression.subs({X: x_value, Y: y_value})
    return sp.simplify((x_value - 1) ** k * (y_value - 1) ** n * value)


def potts_partition(graph: Any, q: Any, coupling: Any, algorithm: str = "deletion") -> Any:
    """``q``-state Potts partition function via the random-cluster model.

    ``coupling`` is the interaction ``K``, and the random-cluster parameter is
    ``v = exp(K) - 1``.
    """
    v = sp.exp(sp.sympify(coupling)) - 1
    return random_cluster_partition(graph, q, v, algorithm=algorithm)
