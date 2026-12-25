"""Public computation entry points."""

from __future__ import annotations

from tuttepoly.algorithms import (
    activity_expansion,
    deletion_contraction,
    evaluate_deletion,
    rank_generating,
)
from tuttepoly.graph import Multigraph, from_networkx
from tuttepoly.poly import TuttePolynomial

_ALGORITHMS = {
    "deletion": deletion_contraction,
    "deletion-contraction": deletion_contraction,
    "rank": rank_generating,
    "rank-generating": rank_generating,
    "activity": activity_expansion,
    "treewidth": None,
}


def tutte_polynomial(
    graph,
    algorithm: str = "deletion",
    edge_order=None,
    edge_selector=None,
    cache=None,
    max_width: int = 8,
) -> TuttePolynomial:
    """Compute the Tutte polynomial of a finite undirected multigraph.

    Parameters
    ----------
    graph :
        A :class:`networkx.Graph`, a :class:`networkx.MultiGraph`, or a
        :class:`~tuttepoly.graph.Multigraph`. Loops and parallel edges are
        allowed. Directed graphs are rejected.
    algorithm : {"deletion", "rank", "activity", "treewidth"}, default "deletion"
        ``"deletion"`` is deletion-contraction with memoization.
        ``"rank"`` is the rank-generating subset expansion, for small graphs.
        ``"activity"`` is the spanning-tree activity expansion.
        ``"treewidth"`` uses a tree decomposition and rejects graphs whose
        decomposition is wider than ``max_width``.
    edge_order : list, optional
        Edge order used only by the activity expansion.
    edge_selector : str or callable, optional
        Edge-selection heuristic used only by deletion-contraction.
    cache : TutteCache or dict, optional
        Reusable cache used only by deletion-contraction.
    max_width : int, default 8
        Largest treewidth accepted by ``algorithm="treewidth"``.

    Returns
    -------
    TuttePolynomial
        Object with a SymPy expression, a SymPy polynomial, and an integer
        coefficient matrix ``coefficients[i, j]`` for ``x**i * y**j``.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    if algorithm not in _ALGORITHMS:
        raise ValueError(f"unknown algorithm {algorithm!r}")
    if algorithm == "activity":
        table = activity_expansion(internal, edge_order=edge_order)
    elif algorithm == "treewidth":
        from tuttepoly.treewidth import tutte_treewidth

        table = tutte_treewidth(internal, max_width=max_width)
    elif algorithm in {"deletion", "deletion-contraction"}:
        table = deletion_contraction(internal, edge_selector=edge_selector, cache=cache)
    else:
        table = _ALGORITHMS[algorithm](internal)
    return TuttePolynomial(table)


def evaluate_at(graph, x_value, y_value, edge_selector=None):
    """Evaluate ``T_G`` at one point without building the coefficient matrix.

    Parameters
    ----------
    graph :
        NetworkX graph or :class:`~tuttepoly.graph.Multigraph`.
    x_value, y_value :
        Evaluation point. Integers, rationals, and SymPy expressions are accepted.
    edge_selector : str or callable, optional
        Edge-selection heuristic used by the deletion-contraction evaluation.

    Returns
    -------
    sympy expression
        Exact value of ``T_G(x_value, y_value)``.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    return evaluate_deletion(internal, x_value, y_value, edge_selector=edge_selector)
