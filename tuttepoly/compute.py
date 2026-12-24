"""Public computation entry points."""

from __future__ import annotations

from tuttepoly.algorithms import activity_expansion, deletion_contraction, rank_generating
from tuttepoly.graph import Multigraph, from_networkx
from tuttepoly.poly import TuttePolynomial

_ALGORITHMS = {
    "deletion": deletion_contraction,
    "deletion-contraction": deletion_contraction,
    "rank": rank_generating,
    "rank-generating": rank_generating,
    "activity": activity_expansion,
}


def tutte_polynomial(graph, algorithm: str = "deletion", edge_order=None) -> TuttePolynomial:
    """Compute the Tutte polynomial of a finite undirected multigraph.

    Parameters
    ----------
    graph :
        A :class:`networkx.Graph`, a :class:`networkx.MultiGraph`, or a
        :class:`~tuttepoly.graph.Multigraph`. Loops and parallel edges are
        allowed. Directed graphs are rejected.
    algorithm : {"deletion", "rank", "activity"}, default "deletion"
        ``"deletion"`` is deletion-contraction with memoization.
        ``"rank"`` is the rank-generating subset expansion, for small graphs.
        ``"activity"`` is the spanning-tree activity expansion.
    edge_order : list, optional
        Edge order used only by the activity expansion.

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
    else:
        table = _ALGORITHMS[algorithm](internal)
    return TuttePolynomial(table)
