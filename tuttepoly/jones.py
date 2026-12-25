"""Jones polynomial of an alternating link from its Tait graph."""

from __future__ import annotations
from typing import Any

import sympy as sp

from tuttepoly.compute import tutte_polynomial
from tuttepoly.duality import planar_dual
from tuttepoly.graph import Multigraph, from_networkx, to_networkx

# Normalization used by this module:
#   <D> = A**(2*v - e - 2) * T_G(-A**(-4), -A**4)
#   V(t) = (-A**(-3))**writhe * <D>, with A = t**(-1/4).
# Here G is the Tait graph, v is its number of vertices, and e is its number
# of edges. The unknot, with no crossings, has Jones polynomial 1.


def tait_graph(diagram: Any) -> Multigraph:
    """Return the Tait graph encoded by ``diagram``.

    Parameters
    ----------
    diagram :
        A mapping with key ``tait_graph``, or a NetworkX graph already
        identified as the Tait graph.
    """
    graph, _writhe, alternating = _parse_diagram(diagram)
    if not alternating:
        raise ValueError("the diagram is not alternating")
    if not isinstance(graph, Multigraph):
        raise TypeError("tait graph must be a multigraph")
    return graph


def jones_polynomial(diagram: Any, variable: Any=None) -> Any:
    """Return the Jones polynomial of an alternating link diagram.

    Parameters
    ----------
    diagram :
        Either a NetworkX graph used as the Tait graph, or a mapping with
        ``tait_graph`` and ``writhe``. Set ``alternating`` to false to reject
        a non-alternating diagram. The unknot may be given as an empty graph
        with writhe 0.
    variable :
        Laurent variable. The default is ``t``.

    Returns
    -------
    sympy expression
    """
    graph, writhe, alternating = _parse_diagram(diagram)
    if not alternating:
        raise ValueError("the diagram is not alternating")
    t = sp.symbols("t") if variable is None else sp.sympify(variable)
    if graph.size() == 0:
        return sp.Integer(1)
    a = sp.symbols("A")
    tutte = tutte_polynomial(graph).expression
    x, y = sp.symbols("x y")
    specialised = tutte.subs({x: -a ** (-4), y: -a ** 4})
    vertices = graph.without_isolates().order()
    bracket = a ** (2 * vertices - graph.size() - 2) * specialised
    jones = ((-a ** (-3)) ** writhe) * bracket
    substituted = sp.expand(jones.subs({a: t ** (sp.Rational(-1, 4))}))
    return sp.powsimp(substituted)


def mirror_diagram(diagram: Any) -> dict[Any, Any]:
    """Return the mirror diagram: dual Tait graph and negated writhe."""
    graph, writhe, alternating = _parse_diagram(diagram)
    if not alternating:
        raise ValueError("the diagram is not alternating")
    if graph.size() == 0:
        dual = Multigraph([0])
    else:
        dual = from_networkx(planar_dual(graph))
    return {"tait_graph": to_networkx(dual), "writhe": -writhe, "alternating": True}


def _parse_diagram(diagram: Any) -> Any:
    if isinstance(diagram, dict):
        if "tait_graph" not in diagram:
            raise ValueError("diagram mapping must contain tait_graph")
        graph = diagram["tait_graph"]
        writhe = int(diagram.get("writhe", 0))
        alternating = bool(diagram.get("alternating", True))
    else:
        graph = diagram
        writhe = 0
        alternating = True
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    return internal, writhe, alternating
