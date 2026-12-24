"""Quickstart examples included by the documentation."""

import networkx as nx

# docs:example tutte
from tuttepoly import tutte_polynomial

result = tutte_polynomial(nx.cycle_graph(5))
assert str(result.expression) == "x**4 + x**3 + x**2 + x + y"
# docs:end tutte

# docs:example matrix
assert int(result.coefficients[4, 0]) == 1
assert int(result.coefficients[0, 1]) == 1
# docs:end matrix
