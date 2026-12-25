"""Merino-Welsh checks and Tutte coefficient sequences."""
from __future__ import annotations
from typing import Any
from dataclasses import dataclass
import sympy as sp
from tuttepoly.compute import tutte_polynomial
from tuttepoly.graph import Multigraph, from_networkx
from tuttepoly.poly import TuttePolynomial, parse_polynomial
OPEN_CONJECTURE_MESSAGE = 'The Merino-Welsh inequality for graphs remains open. A passing check is a check on this graph, not a proof.'

@dataclass(frozen=True)
class InequalityCheck:
    """Result of the Merino-Welsh and nonnegativity checks.

    When the graph has a loop or a bridge, ``hypotheses_hold`` is false and
    the inequality fields are ``None`` rather than true.
    """
    spanning_trees: int
    acyclic_orientations: int
    totally_cyclic_orientations: int
    loopless: bool
    bridgeless: bool
    connected: bool
    hypotheses_hold: bool
    original_holds: bool | None
    additive_holds: bool | None
    multiplicative_holds: bool | None
    coefficients_nonnegative: bool
    message: str

def check_tutte_inequalities(graph: Any, algorithm: str='deletion') -> InequalityCheck:
    """Check Merino-Welsh inequalities and coefficient nonnegativity.

    For a connected graph with no loops and no bridges, the original check is
    ``max(T(2, 0), T(0, 2)) >= T(1, 1)``. The additive check is
    ``T(2, 0) + T(0, 2) >= 2 T(1, 1)``, and the multiplicative check is
    ``T(2, 0) * T(0, 2) >= T(1, 1)**2``. These checks do not prove the
    conjecture.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    tutte = tutte_polynomial(internal, algorithm=algorithm)
    trees = int(tutte.evaluate(1, 1))
    acyclic = int(tutte.evaluate(2, 0))
    cyclic = int(tutte.evaluate(0, 2))
    loopless = internal.loop_count() == 0
    bridgeless = not internal.bridges()
    connected = internal.order() > 0 and internal.component_count() == 1
    hypotheses = loopless and bridgeless and connected
    nonnegative = all((coeff >= 0 for _i, _j, coeff in tutte.nonzero_coefficients()))
    if not hypotheses:
        reasons = []
        if not connected:
            reasons.append('the graph is not connected')
        if not loopless:
            reasons.append('the graph has a loop')
        if not bridgeless:
            reasons.append('the graph has a bridge')
        message = 'The Merino-Welsh hypotheses do not hold because ' + ' and '.join(reasons) + '. ' + OPEN_CONJECTURE_MESSAGE
        return InequalityCheck(spanning_trees=trees, acyclic_orientations=acyclic, totally_cyclic_orientations=cyclic, loopless=loopless, bridgeless=bridgeless, connected=connected, hypotheses_hold=False, original_holds=None, additive_holds=None, multiplicative_holds=None, coefficients_nonnegative=nonnegative, message=message)
    original = max(acyclic, cyclic) >= trees
    additive = acyclic + cyclic >= 2 * trees
    multiplicative = acyclic * cyclic >= trees * trees
    return InequalityCheck(spanning_trees=trees, acyclic_orientations=acyclic, totally_cyclic_orientations=cyclic, loopless=loopless, bridgeless=bridgeless, connected=connected, hypotheses_hold=True, original_holds=original, additive_holds=additive, multiplicative_holds=multiplicative, coefficients_nonnegative=nonnegative, message=OPEN_CONJECTURE_MESSAGE)

def coefficient_sequence(polynomial: Any, axis: str='x') -> list[int]:
    """Return Tutte coefficients along one variable after setting the other to 1.

    ``axis="x"`` sets ``y = 1`` and returns the coefficients of
    ``1, x, x**2, ...``. ``axis="y"`` sets ``x = 1`` and returns the
    coefficients of ``1, y, y**2, ...``.
    """
    tutte = polynomial if isinstance(polynomial, TuttePolynomial) else parse_polynomial(polynomial)
    x, y = sp.symbols('x y')
    if axis == 'x':
        univariate = sp.Poly(sp.expand(tutte.expression.subs({y: 1})), x)
    elif axis == 'y':
        univariate = sp.Poly(sp.expand(tutte.expression.subs({x: 1})), y)
    else:
        raise ValueError("axis must be 'x' or 'y'")
    if univariate.is_zero:
        return [0]
    degree = univariate.degree()
    return [int(univariate.coeff_monomial(symbol ** power)) for power, symbol in ((p, univariate.gens[0]) for p in range(degree + 1))]
