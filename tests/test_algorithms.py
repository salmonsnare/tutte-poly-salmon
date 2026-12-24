"""Agreement of independent algorithms and of NetworkX."""

import networkx as nx
import sympy as sp

from tuttepoly import tutte_polynomial


def test_algorithms_agree_on_small_atlas_graphs():
    checked = 0
    for graph in nx.graph_atlas_g():
        if graph.order() == 0 or graph.size() > 10:
            continue
        deletion = tutte_polynomial(graph, algorithm="deletion")
        rank = tutte_polynomial(graph, algorithm="rank")
        activity = tutte_polynomial(graph, algorithm="activity")
        assert deletion == rank
        assert deletion == activity
        checked += 1
    assert checked > 100


def test_agreement_with_networkx_where_defined():
    checked = 0
    for graph in nx.graph_atlas_g():
        if graph.order() == 0 or graph.size() > 12:
            continue
        ours = tutte_polynomial(graph).expression
        theirs = nx.tutte_polynomial(graph)
        assert sp.expand(ours - theirs) == 0
        checked += 1
    assert checked > 100

    multi = nx.MultiGraph()
    multi.add_edge(0, 1)
    multi.add_edge(0, 1)
    multi.add_edge(1, 1)
    assert sp.expand(tutte_polynomial(multi).expression - nx.tutte_polynomial(multi)) == 0
