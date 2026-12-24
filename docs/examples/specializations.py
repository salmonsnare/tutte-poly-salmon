"""Specialization examples included by the documentation."""

import networkx as nx

# docs:example counts
from tuttepoly import spanning_tree_count, chromatic_polynomial

assert spanning_tree_count(nx.petersen_graph()) == 2000
print(chromatic_polynomial(nx.cycle_graph(3)))
# docs:end counts
