Specializations
===============

Once the Tutte polynomial is known, several invariants are evaluations or
short substitutions.

* ``T(1, 1)`` is the number of spanning trees of a connected graph.
* ``T(2, 1)`` is the number of spanning forests.
* ``T(1, 2)`` is the number of connected spanning subgraphs of a connected
  graph.
* ``T(2, 0)`` is the number of acyclic orientations.
* The chromatic polynomial is
  :math:`(-1)^{n-k} t^k T(1-t, 0)`.
* The flow polynomial is
  :math:`(-1)^{m-n+k} T(0, 1-t)`.
* The reliability polynomial uses the evaluation at
  :math:`(1, 1/(1-p))`.
* The random-cluster partition function is the Fortuin–Kasteleyn form of
  the Tutte polynomial.

.. literalinclude:: ../examples/specializations.py
   :language: python
   :start-after: # docs:example counts
   :end-before: # docs:end counts

``chromatic_roots`` and ``flow_roots`` return the roots of those
polynomials. A root is treated as real when its imaginary part is at most
``1e-8``. ``random_cluster_numeric`` and ``potts_numeric`` return Python
floats. ``planar_dual`` accepts a rotation system, and ``is_self_dual``
checks whether a plane graph is isomorphic to that dual.

For a planar graph, :func:`~tuttepoly.duality.check_duality` builds a
combinatorial dual and checks :math:`T_{G^*}(x, y) = T_G(y, x)`.

See :doc:`../api/specialize` and :doc:`../api/duality`.
