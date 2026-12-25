"""Examples for the 0.3.0 computations."""

import networkx as nx
import sympy as sp

# docs:example release-0-3
from tuttepoly import (
    bollobas_riordan,
    check_tutte_inequalities,
    chromatic_roots,
    plane_ribbon_graph,
    strip_tutte_polynomial,
    tutte_polynomial,
)
from tuttepoly.ribbon import tutte_from_bollobas_riordan

ribbon = plane_ribbon_graph(nx.cycle_graph(4))
recovered = tutte_from_bollobas_riordan(bollobas_riordan(ribbon))
assert sp.expand(recovered - tutte_polynomial(nx.cycle_graph(4)).expression) == 0
assert strip_tutte_polynomial(2, 3) == tutte_polynomial(nx.grid_2d_graph(2, 3))
roots = chromatic_roots(nx.complete_graph(3))
assert len(roots) == 3
checked = check_tutte_inequalities(nx.cycle_graph(5))
assert checked.hypotheses_hold and checked.original_holds
# docs:end release-0-3
