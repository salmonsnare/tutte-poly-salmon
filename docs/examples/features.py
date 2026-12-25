"""Examples for point evaluation, serialization, and the treewidth algorithm."""

import networkx as nx

# docs:example evaluate-at
from tuttepoly import evaluate_at, tutte_polynomial

assert evaluate_at(nx.petersen_graph(), 1, 1) == 2000
assert tutte_polynomial(nx.cycle_graph(6), algorithm="treewidth") == tutte_polynomial(
    nx.cycle_graph(6)
)
# docs:end evaluate-at

# docs:example serialize
from tuttepoly import from_graph6, to_graph6

text = to_graph6(nx.cycle_graph(5))
assert tutte_polynomial(from_graph6(text)) == tutte_polynomial(nx.cycle_graph(5))
# docs:end serialize
