"""Inverse-search examples included by the documentation."""

import networkx as nx

# docs:example inverse
from tuttepoly import graphs_from_tutte, tutte_polynomial

target = tutte_polynomial(nx.cycle_graph(3)).expression
result = graphs_from_tutte(target, max_vertices=4, max_edges=5)
assert result.graphs
assert result.exhaustive
# docs:end inverse
