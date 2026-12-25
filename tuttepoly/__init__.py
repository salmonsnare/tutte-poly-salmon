"""Tutte polynomials of finite multigraphs, specializations, and inverse search."""

from tuttepoly.cache import TutteCache
from tuttepoly.compute import evaluate_at, tutte_polynomial
from tuttepoly.duality import check_duality, is_self_dual, planar_dual
from tuttepoly.graph import Multigraph, from_networkx, graphs_isomorphic, to_networkx
from tuttepoly.inequalities import (
    InequalityCheck,
    check_tutte_inequalities,
    coefficient_sequence,
)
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
from tuttepoly.jones import jones_polynomial, mirror_diagram, tait_graph
from tuttepoly.matroid import matroid_tutte_polynomial, matrix_rank
from tuttepoly.multivariate import multivariate_tutte
from tuttepoly.numeric import potts_numeric, random_cluster_numeric
from tuttepoly.poly import TuttePolynomial
from tuttepoly.ribbon import RibbonGraph, bollobas_riordan, plane_ribbon_graph
from tuttepoly.roots import chromatic_roots, flow_roots, plot_roots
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
from tuttepoly.signed import signed_tutte_polynomial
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
from tuttepoly.strips import grid_strip, strip_recurrence, strip_tutte_polynomial
from tuttepoly.treewidth import treewidth_decomposition

__version__ = "0.3.0"

__all__ = [
    "InequalityCheck",
    "InvalidTuttePolynomial",
    "InverseSearchResult",
    "Multigraph",
    "RibbonGraph",
    "TutteCache",
    "TutteInvariants",
    "TuttePolynomial",
    "acyclic_orientation_count",
    "bollobas_riordan",
    "check_duality",
    "check_tutte_inequalities",
    "chromatic_polynomial",
    "chromatic_roots",
    "coefficient_sequence",
    "connected_spanning_subgraph_count",
    "evaluate",
    "evaluate_at",
    "flow_polynomial",
    "flow_roots",
    "from_graph6",
    "from_networkx",
    "from_sparse6",
    "graph_from_json",
    "graph_to_json",
    "graphs_from_tutte",
    "graphs_isomorphic",
    "grid_strip",
    "is_self_dual",
    "is_tutte_unique",
    "jones_polynomial",
    "matroid_tutte_polynomial",
    "matrix_rank",
    "mirror_diagram",
    "multivariate_tutte",
    "plane_ribbon_graph",
    "planar_dual",
    "plot_roots",
    "polynomial_from_json",
    "polynomial_to_json",
    "potts_numeric",
    "potts_partition",
    "random_cluster_numeric",
    "random_cluster_partition",
    "read_invariants",
    "reliability_polynomial",
    "signed_tutte_polynomial",
    "spanning_forest_count",
    "spanning_tree_count",
    "strip_recurrence",
    "strip_tutte_polynomial",
    "tait_graph",
    "to_graph6",
    "to_networkx",
    "to_sparse6",
    "treewidth_decomposition",
    "tutte_equivalence_classes",
    "tutte_equivalent_pairs",
    "tutte_polynomial",
]
