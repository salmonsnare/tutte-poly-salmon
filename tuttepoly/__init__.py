"""Tutte polynomials of finite multigraphs, specializations, and inverse search."""

from tuttepoly.compute import tutte_polynomial
from tuttepoly.duality import check_duality, planar_dual
from tuttepoly.graph import Multigraph, from_networkx, graphs_isomorphic, to_networkx
from tuttepoly.inverse import (
    InvalidTuttePolynomial,
    InverseSearchResult,
    TutteInvariants,
    graphs_from_tutte,
    read_invariants,
    tutte_equivalent_pairs,
)
from tuttepoly.poly import TuttePolynomial
from tuttepoly.specialize import (
    acyclic_orientation_count,
    chromatic_polynomial,
    connected_spanning_subgraph_count,
    evaluate,
    flow_polynomial,
    potts_partition,
    random_cluster_partition,
    reliability_polynomial,
    spanning_forest_count,
    spanning_tree_count,
)

__version__ = "0.1.0"

__all__ = [
    "InvalidTuttePolynomial",
    "InverseSearchResult",
    "Multigraph",
    "TutteInvariants",
    "TuttePolynomial",
    "acyclic_orientation_count",
    "check_duality",
    "chromatic_polynomial",
    "connected_spanning_subgraph_count",
    "evaluate",
    "flow_polynomial",
    "from_networkx",
    "graphs_from_tutte",
    "graphs_isomorphic",
    "planar_dual",
    "potts_partition",
    "random_cluster_partition",
    "read_invariants",
    "reliability_polynomial",
    "spanning_forest_count",
    "spanning_tree_count",
    "to_networkx",
    "tutte_equivalent_pairs",
    "tutte_polynomial",
]
