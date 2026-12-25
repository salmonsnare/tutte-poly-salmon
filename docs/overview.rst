Overview
========

The Tutte polynomial :math:`T_G(x, y)` of a graph is the rank-generating
function

.. math::

   T_G(x, y) = \sum_{A \subseteq E(G)}
   (x-1)^{r(E)-r(A)} (y-1)^{|A|-r(A)}.

The same polynomial satisfies deletion-contraction and, for a connected
graph, a spanning-tree activity expansion. Isolated vertices do not change
the polynomial.

.. list-table::
   :header-rows: 1
   :widths: 32 68

   * - Piece
     - In tutte-poly-salmon
   * - Multigraph
     - :class:`~tuttepoly.graph.Multigraph`
   * - Tutte polynomial
     - :func:`~tuttepoly.compute.tutte_polynomial`
   * - Specializations
     - :mod:`tuttepoly.specialize`
   * - Inverse search
     - :func:`~tuttepoly.inverse.graphs_from_tutte`
   * - Planar duality
     - :func:`~tuttepoly.duality.check_duality`
   * - Point evaluation
     - :func:`~tuttepoly.compute.evaluate_at`
   * - Treewidth algorithm
     - ``algorithm="treewidth"``
   * - Matroid input
     - :func:`~tuttepoly.matroid.matroid_tutte_polynomial`
   * - Ribbon graph
     - :func:`~tuttepoly.ribbon.bollobas_riordan`
   * - Grid strip
     - :func:`~tuttepoly.strips.strip_tutte_polynomial`
   * - Signed graph
     - :func:`~tuttepoly.signed.signed_tutte_polynomial`

The default algorithm is deletion-contraction with memoization keyed by an
isomorphism-invariant canonical form. Loops and bridges are factored, and the
polynomial is multiplied over connected components and blocks. The subset
expansion and the activity expansion are independent checks.

References
----------

- W. T. Tutte, A contribution to the theory of chromatic polynomials, Canad. J. Math. 6 (1954)
- G. Haggard, D. J. Pearce, G. Royle, Computing Tutte polynomials, ACM Trans. Math. Softw. 37 (2010)
