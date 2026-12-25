"""Tutte polynomials of finite multigraphs, specializations, and inverse search."""

from tuttepoly.cache import TutteCache
from tuttepoly.compute import evaluate_at, tutte_polynomial
from tuttepoly.jones import jones_polynomial, mirror_diagram, tait_graph
from tuttepoly.matroid import matroid_tutte_polynomial, matrix_rank
from tuttepoly.multivariate import multivariate_tutte
from tuttepoly.serialize import (
    from_graph6,
    from_sparse6,
    graph_from_json,
    graph_to_json,
    polynomial_from_json,
    polynomial_to_json,
    to_graph6,
    to_sparse6,
)
from tuttepoly.treewidth import treewidth_decomposition
from tuttepoly.duality import check_duality, planar_dual
from tuttepoly.graph import Multigraph, from_networkx, graphs_isomorphic, to_networkx
from tuttepoly.inverse import (
    InvalidTuttePolynomial,
    InverseSearchResult,
    TutteInvariants,
    graphs_from_tutte,
    is_tutte_unique,
    read_invariants,
    tutte_equivalence_classes,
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

__version__ = "0.2.0"

__all__ = [
    "InvalidTuttePolynomial",
    "InverseSearchResult",
    "Multigraph",
    "TutteInvariants",
    "TutteCache",
    "TuttePolynomial",
    "evaluate_at",
    "from_graph6",
    "from_sparse6",
    "graph_from_json",
    "graph_to_json",
    "is_tutte_unique",
    "jones_polynomial",
    "matroid_tutte_polynomial",
    "matrix_rank",
    "mirror_diagram",
    "multivariate_tutte",
    "polynomial_from_json",
    "polynomial_to_json",
    "tait_graph",
    "to_graph6",
    "to_sparse6",
    "treewidth_decomposition",
    "tutte_equivalence_classes",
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
