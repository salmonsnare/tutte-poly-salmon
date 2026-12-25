"""Transfer-matrix Tutte polynomials for fixed-width grid strips."""
from __future__ import annotations
from typing import Any
import networkx as nx
import sympy as sp
from tuttepoly.compute import tutte_polynomial
from tuttepoly.poly import TuttePolynomial, X, Y
SUPPORTED_WIDTHS = (1, 2, 3)

def grid_strip(width: int, length: int) -> nx.Graph:
    """Return the grid graph with ``width`` rows and ``length`` columns.

    Width 1 is the path on ``length`` vertices. Both dimensions must be
    positive integers.
    """
    if not isinstance(width, int) or not isinstance(length, int):
        raise TypeError('width and length must be integers')
    if width < 1 or length < 1:
        raise ValueError('width and length must be positive')
    return nx.grid_2d_graph(width, length)

def strip_tutte_polynomial(width: int, length: int) -> TuttePolynomial:
    """Return the Tutte polynomial of a grid strip by a transfer matrix.

    Supported widths are 1, 2, and 3. The computation builds the
    random-cluster partition function column by column, then converts it to
    the Tutte polynomial.
    """
    _require_width(width)
    if not isinstance(length, int) or length < 1:
        raise ValueError('length must be a positive integer')
    q, v = sp.symbols('q v')
    partition = _strip_random_cluster(width, length, q, v)
    vertices = width * length
    substituted = partition.subs({q: (X - 1) * (Y - 1), v: Y - 1})
    tutte = sp.simplify(sp.cancel(substituted / ((X - 1) * (Y - 1) ** vertices)))
    return TuttePolynomial(sp.expand(tutte))

def strip_recurrence(width: int) -> dict[str, object]:
    """Return a linear recurrence for the strip Tutte polynomials.

    The result contains ``order`` and ``coefficients``. If the coefficients
    are ``c_0, ..., c_r``, then

    ``c_0 T_n + c_1 T_{n-1} + ... + c_r T_{n-r} = 0``

    for every length ``n`` greater than the order, with ``T_n`` the Tutte
    polynomial of the width-``width`` strip of length ``n``.
    """
    _require_width(width)
    max_order = {1: 1, 2: 2, 3: 4}[width]
    sequence: list[sp.Expr] = []
    for length in range(1, 2 * max_order + 3):
        sequence.append(strip_tutte_polynomial(width, length).expression)
        for order in range(1, max_order + 1):
            if len(sequence) < 2 * order + 1:
                continue
            coefficients = _fit_recurrence(sequence, order)
            if coefficients is not None:
                return {'order': order, 'coefficients': coefficients, 'width': width}
    raise RuntimeError(f'no recurrence of order at most {max_order} was found for width {width}')

def _require_width(width: int) -> None:
    if width not in SUPPORTED_WIDTHS:
        supported = ', '.join((str(item) for item in SUPPORTED_WIDTHS))
        raise ValueError(f'supported widths are {supported}')

def _strip_random_cluster(width: int, length: int, q: Any, v: Any) -> Any:
    """Column transfer matrix for the random-cluster partition function."""
    start = _canonical(tuple(range(width)))
    states: dict[tuple[int, ...], sp.Expr] = {start: sp.Integer(1)}
    states = _add_vertical_edges(states, width, v)
    for _column in range(1, length):
        states = _transfer_column(states, width, q, v)
    total = sp.Integer(0)
    for partition, value in states.items():
        total += value * q ** len(set(partition))
    return sp.expand(total)

def _transfer_column(states: Any, width: int, q: Any, v: Any) -> Any:
    grown: dict[tuple[int, ...], sp.Expr] = {}
    for partition, value in states.items():
        labels = list(partition)
        next_label = max(labels) + 1 if labels else 0
        extended = labels + list(range(next_label, next_label + width))
        grown[_canonical(tuple(extended))] = grown.get(_canonical(tuple(extended)), 0) + value
    for row in range(width):
        grown = _branch_edge(grown, row, width + row, v)
    closed: dict[tuple[int, ...], sp.Expr] = {}
    for partition, value in grown.items():
        old = partition[:width]
        new = partition[width:]
        surviving = set(new)
        factor = sp.Integer(1)
        for label in set(old):
            if label not in surviving:
                factor *= q
        key = _canonical(new)
        closed[key] = closed.get(key, 0) + value * factor
    return _add_vertical_edges(closed, width, v)

def _add_vertical_edges(states: Any, width: int, v: Any) -> Any:
    for row in range(width - 1):
        states = _branch_edge(states, row, row + 1, v)
    return states

def _branch_edge(states: Any, left: int, right: int, v: Any) -> Any:
    branched: dict[tuple[int, ...], sp.Expr] = {}
    for partition, value in states.items():
        branched[partition] = branched.get(partition, 0) + value
        merged = _merge(partition, left, right)
        branched[merged] = branched.get(merged, 0) + value * v
    return {key: sp.expand(value) for key, value in branched.items()}

def _merge(partition: tuple[int, ...], left: int, right: int) -> tuple[int, ...]:
    labels = list(partition)
    a = labels[left]
    b = labels[right]
    if a == b:
        return partition
    keep, drop = (a, b) if a < b else (b, a)
    labels = [keep if label == drop else label for label in labels]
    return _canonical(tuple(labels))

def _canonical(partition: tuple[int, ...]) -> tuple[int, ...]:
    remap: dict[int, int] = {}
    result = []
    for label in partition:
        if label not in remap:
            remap[label] = len(remap)
        result.append(remap[label])
    return tuple(result)

def _fit_recurrence(sequence: list[sp.Expr], order: int) -> list[sp.Expr] | None:
    """Fit c_0 T_n + ... + c_order T_{n-order} = 0 with c_0 = 1."""
    if len(sequence) < 2 * order + 1:
        return None
    matrix = []
    rhs = []
    for offset in range(order):
        index = order + offset
        window = sequence[index - order:index + 1]
        matrix.append([window[order - slot] for slot in range(1, order + 1)])
        rhs.append(-window[order])
    try:
        solved = sp.linsolve((sp.Matrix(matrix), sp.Matrix(rhs)))
    except Exception:
        return None
    if not solved:
        return None
    values = list(solved)[0]
    if any((getattr(value, 'free_symbols', set()) - {X, Y} for value in values)):
        return None
    coefficients = [sp.Integer(1)]
    for value in values:
        simplified = sp.simplify(sp.cancel(value))
        if not simplified.is_polynomial(X, Y):
            return None
        coefficients.append(sp.expand(simplified))
    if not _recurrence_holds(sequence, coefficients):
        return None
    return coefficients

def _recurrence_holds(sequence: list[sp.Expr], coefficients: list[sp.Expr]) -> bool:
    order = len(coefficients) - 1
    for index in range(order, len(sequence)):
        total = sp.Integer(0)
        for slot, coeff in enumerate(coefficients):
            total += coeff * sequence[index - slot]
        if sp.expand(total) != 0:
            return False
    return True

def strip_matches_deletion(width: int, length: int) -> bool:
    """Return True when the strip polynomial agrees with deletion-contraction."""
    return strip_tutte_polynomial(width, length) == tutte_polynomial(grid_strip(width, length))
