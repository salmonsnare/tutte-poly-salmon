Comparison with existing tools
==============================

This note records software that computes Tutte polynomials. Each entry was
checked against documentation or source. Features that were not found are
marked absent. No speed ranking is claimed beyond the measured timings at
the end.

NetworkX
--------

* Language: Python. License: 3-clause BSD. Maintenance: active; the
  function is part of NetworkX 3.7.
* Algorithm: iterative deletion-contraction. The source converts the input
  to a ``MultiGraph``, skips loops and bridges when choosing an edge, and
  returns a SymPy expression.
* Multigraphs and loops: the documentation describes an undirected NetworkX
  graph. In NetworkX 3.7, ``tutte_polynomial`` returned the expected values
  on a multigraph with parallel edges and on a graph with a loop.
* Specializations: the docstring lists evaluations such as ``T(1, 1)``,
  ``T(1, 2)``, ``T(2, 1)``, ``T(2, 0)``, and ``T(0, 2)``. A separate
  ``chromatic_polynomial`` function is provided. Flow, reliability, Potts,
  duality, and inverse search are not part of this function.
* Inverse search: not offered.
* NetworkX interoperability: native.
* Performance: no memoization or isomorphism cache appears in the published
  source.

SageMath
--------

* Language: SageMath, with a Python implementation of the graph algorithm.
  License: GPL, as for SageMath. Maintenance: present in the current Sage
  graph reference.
* Algorithm: ``Graph.tutte_polynomial`` uses deletion-contraction following
  the Haggard–Pearce–Royle approach, with an optional edge selector and a
  cache. The matroid method ``Matroid.tutte_polynomial`` enumerates bases
  and their internal and external activities.
* Multigraphs and loops: the graph implementation documents helpers for
  loops and multiedges, and examples enable both.
* Specializations: the graph documentation derives the chromatic polynomial
  from the Tutte polynomial. Sage also has separate chromatic methods.
  Inverse search from a polynomial to a graph is not documented.
* NetworkX interoperability: Sage graphs can be converted, but the Tutte
  method itself is a Sage method.
* Performance: the documentation describes caching of intermediate graphs.

Haggard–Pearce–Royle ``tutte``
------------------------------

* Language: C++. License: a permissive notice in the source, with nauty
  under its own terms. The GitHub repository reports BSD-3-Clause.
* Maintenance: version 0.9.19 is dated June 2022; the GitHub repository was
  last pushed in January 2024.
* Algorithm: deletion-contraction with reductions for loops, multiedges,
  cycles, and ears, block decomposition, nauty canonical labels, and a
  cache. Command-line modes compute chromatic and flow polynomials.
* Multigraphs and loops: the source reduces loops and multiedges.
* Specializations: Tutte, chromatic, and flow modes are present in the
  source. Inverse search is not offered.
* NetworkX interoperability: none in the command-line program.
* Performance: the project pages describe large computations, including a
  distributed computation of the Tutte polynomial of the truncated
  icosahedron. Those reports are not reproduced here.

Björklund–Husfeldt–Kaski–Koivisto ``tutte_bhkk``
-------------------------------------------------

* Language: C, with a small Python wrapper. License: no license file is
  declared on the repository. Maintenance: the Python wrapper was updated
  for Python 3 in 2023.
* Algorithm: vertex-exponential inclusion-exclusion, with coefficients
  recovered by the Chinese remainder theorem.
* Multigraphs and loops: the wrapper states that the input is a simple,
  loopless, unweighted, undirected graph, and it builds a 0-1 adjacency
  matrix.
* Specializations: the program prints a coefficient table. The wrapper can
  emit a SymPy-style string. Inverse search is not offered.
* NetworkX interoperability: ``tutte_poly(G)`` accepts a NetworkX graph
  under the simple-graph restriction.
* Performance: the authors describe the method as a worst-case
  vertex-exponential algorithm and note that deletion-contraction can be
  better on sparse or highly symmetric inputs. No new measurement of this
  program was made here.

Mathematica ``TuttePolynomial``
-------------------------------

* Language: Wolfram Language. License: proprietary. Maintenance: documented
  as a built-in function.
* Algorithm: the documentation defines the polynomial by the usual subset
  sum and does not name an implementation algorithm.
* Multigraphs and loops: the documentation states that the function works
  with undirected graphs, directed graphs, multigraphs, and mixed graphs.
* Specializations: the documentation shows spanning-tree, forest,
  connected-spanning-subgraph, acyclic-orientation, and strong-orientation
  evaluations, and it writes chromatic, flow, and reliability polynomials
  from the Tutte polynomial.
* Inverse search: not documented.
* NetworkX interoperability: none.

Maple ``GraphTheory[TuttePolynomial]``
--------------------------------------

* Language: Maple. License: proprietary. Maintenance: documented in the
  current GraphTheory help pages. The older ``networks[tuttepoly]`` command
  is marked deprecated.
* Algorithm: deletion-contraction, remembering polynomials of connected
  subgraphs and using a canonical edge ordering.
* Multigraphs and loops: the GraphTheory overview says the package does not
  support multigraphs. The Tutte help page says positive integer edge
  weights are interpreted as multiple edges. Loops are part of the stated
  recurrence.
* Specializations: the same help page documents chromatic, flow, rank,
  acyclic, and reliability polynomials.
* Inverse search: not documented.
* NetworkX interoperability: none.

tusc
----

* Language: Python. License: MIT. Maintenance: described as a work in
  progress; the repository was last pushed in January 2022 and the README
  says it was tested on Python 3.8.
* Algorithm: recursive deletion-contraction on NetworkX graphs, with
  bridges and loops handled as a base case.
* Multigraphs and loops: the Tutte class accepts a NetworkX graph and
  collects loops. Parallel-edge behaviour follows the NetworkX input.
* Specializations: the Tutte object can be evaluated at a point. A separate
  chromatic class is included. Inverse search is not offered.
* NetworkX interoperability: yes.

pyrmathgraphinvariants
----------------------

* Language: Rust with a Python wheel. License: MIT or Apache-2.0.
  Maintenance: versions 0.1.1 and 0.1.2 were published in December 2026.
* Algorithm: deletion and contraction.
* Multigraphs and loops: the Python graph type is a simple adjacency-bit
  representation of at most 32 vertices. ``tutte_polynomial`` accepts at
  most 24 edges.
* Specializations: the package separately offers a chromatic polynomial and
  a spanning-tree count. Inverse search is not documented.
* NetworkX interoperability: the documented constructors build the
  package's own ``Graph`` type.

Other programs checked
----------------------

* ``andreabedini/tutte`` is a C++ program that computes the Tutte
  polynomial by a tree-decomposed transfer matrix. Its README requires a
  connected input and offers flow and chromatic options. It has no NetworkX
  interface and no inverse search.
* GraphCalc was returned by a PyPI search for Tutte polynomials. Its
  invariant source mentions the Nash-Williams–Tutte arboricity theorem and
  does not define a Tutte polynomial function.
* A GitHub repository named for Tutte-equivalence visualisation contained
  only a short README and no search implementation.

What this package adds
----------------------

The checked Python tools compute a Tutte polynomial, and several systems
evaluate specializations. This package provides inverse search, Tutte
equivalence classes, and bounded Tutte-uniqueness checks, together with
multigraph input and the specializations listed in the API reference.

Release 0.2.0 adds features that the comparison found in other tools:
edge-selection heuristics and a reusable cache, as in the SageMath graph
method; a command-line interface; graph6 and sparse6 serialization; matroid
input from a matrix; a multivariate Tutte polynomial with edge weights; the
Jones polynomial of an alternating link from its Tait graph; and a
treewidth-based algorithm. Point evaluation can be done without building the
coefficient matrix.

Release 0.3.0 adds the Bollobas-Riordan polynomial of a ribbon graph,
transfer-matrix Tutte polynomials for grid strips of width 1, 2, and 3,
chromatic and flow roots, floating-point random-cluster and Potts values,
Kauffman's polynomial of a signed graph, Merino-Welsh checks, parallel
deletion-contraction, sparse coefficient output, self-dual plane graphs,
strict type checking, and a small benchmark script. The Merino-Welsh
inequality for graphs remains open; a passing check is not a proof.
Benchmark times depend on the machine and are not a general speed claim.

Measured comparison with NetworkX
---------------------------------

The following times are single-process wall times on one Linux x86_64
machine with CPython 3.12 and NetworkX 3.7. Each entry is the mean of
repeated calls after one warm-up, except ``K_5`` and ``K_6``, which were
timed once after warm-up.

.. list-table::
   :header-rows: 1

   * - Graph
     - tutte-poly-salmon
     - NetworkX 3.7
   * - ``K_4``
     - 0.004 s
     - 0.020 s
   * - Petersen graph
     - 0.071 s
     - 1.371 s
   * - ``K_5``
     - 0.017 s
     - 0.067 s
   * - ``K_6``
     - 0.099 s
     - 0.836 s

These numbers depend on the machine, the Python build, and the cache state.
They are not a claim about other inputs or other installations.
