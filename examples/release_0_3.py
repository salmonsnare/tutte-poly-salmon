"""Ribbon graphs, strips, roots, numeric values, and signed graphs."""

import networkx as nx
import sympy as sp

from tuttepoly import (
    bollobas_riordan,
    check_tutte_inequalities,
    chromatic_roots,
    plane_ribbon_graph,
    random_cluster_numeric,
    signed_tutte_polynomial,
    strip_recurrence,
    strip_tutte_polynomial,
    tutte_polynomial,
)
from tuttepoly.ribbon import tutte_from_bollobas_riordan
from tuttepoly.signed import tutte_from_positive_signed


def main() -> None:
    cycle = nx.cycle_graph(4)
    ribbon = plane_ribbon_graph(cycle)
    recovered = tutte_from_bollobas_riordan(bollobas_riordan(ribbon))
    assert sp.expand(recovered - tutte_polynomial(cycle).expression) == 0
    print("strip", strip_tutte_polynomial(2, 4).expression)
    print("recurrence", strip_recurrence(2)["order"])
    print("roots", chromatic_roots(nx.complete_graph(3)))
    print("numeric", random_cluster_numeric(cycle, 3, 0.5))
    signed = signed_tutte_polynomial(nx.complete_graph(3), [1, 1, 1])
    restored = tutte_from_positive_signed(signed, 3, 1)
    assert sp.expand(restored - tutte_polynomial(nx.complete_graph(3)).expression) == 0
    checked = check_tutte_inequalities(nx.complete_graph(4))
    print("inequality", checked.original_holds)
    print("sparse", tutte_polynomial(cycle).nonzero_coefficients())
    print("parallel", tutte_polynomial(nx.petersen_graph(), workers=2) == tutte_polynomial(nx.petersen_graph()))


if __name__ == "__main__":
    main()
