"""Public computation entry points."""
from __future__ import annotations
from typing import Any
from tuttepoly.algorithms import activity_expansion, deletion_contraction, evaluate_deletion, rank_generating
from tuttepoly.graph import Multigraph, from_networkx
from tuttepoly.poly import TuttePolynomial
_ALGORITHMS = {'deletion': deletion_contraction, 'deletion-contraction': deletion_contraction, 'rank': rank_generating, 'rank-generating': rank_generating, 'activity': activity_expansion, 'treewidth': None}

def tutte_polynomial(graph: Any, algorithm: str='deletion', edge_order: Any=None, edge_selector: Any=None, cache: Any=None, max_width: int=8, workers: int=1) -> TuttePolynomial:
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
    workers : int, default 1
        Process count for deletion-contraction. ``1`` keeps the
        single-process path. A larger value computes independent connected
        components in a process pool, and splits the two branches of a
        deletion-contraction step when the graph has at least
        ``PARALLEL_EDGE_THRESHOLD`` edges. The threshold is 10. Parallel
        execution returns the same coefficients as ``workers=1``.

    Returns
    -------
    TuttePolynomial
        Object with a SymPy expression, a SymPy polynomial, and an integer
        coefficient matrix ``coefficients[i, j]`` for ``x**i * y**j``.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    if not isinstance(workers, int) or isinstance(workers, bool) or workers < 1:
        raise ValueError('workers must be a positive integer')
    if algorithm not in _ALGORITHMS:
        raise ValueError(f'unknown algorithm {algorithm!r}')
    if workers != 1 and algorithm not in {'deletion', 'deletion-contraction'}:
        raise ValueError("workers greater than 1 requires algorithm='deletion'")
    if algorithm == 'activity':
        table = activity_expansion(internal, edge_order=edge_order)
    elif algorithm == 'treewidth':
        from tuttepoly.treewidth import tutte_treewidth
        table = tutte_treewidth(internal, max_width=max_width)
    elif algorithm in {'deletion', 'deletion-contraction'}:
        table = deletion_contraction(internal, edge_selector=edge_selector, cache=cache, workers=workers)
    else:
        table = rank_generating(internal)
    return TuttePolynomial(table)

def evaluate_at(graph: Any, x_value: Any, y_value: Any, edge_selector: Any=None) -> Any:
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
