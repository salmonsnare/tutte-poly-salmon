Further computations
====================

Deletion-contraction accepts an edge selector. ``evaluate_at`` evaluates the
Tutte polynomial at one point without building the coefficient matrix.
``algorithm="treewidth"`` uses a tree decomposition and rejects a graph whose
decomposition is wider than ``max_width``.

.. literalinclude:: ../examples/features.py
   :language: python
   :start-after: # docs:example evaluate-at
   :end-before: # docs:end evaluate-at

Graphs and polynomials can be stored as JSON. Simple graphs can be written in
graph6 format, and multigraphs with loops can be written in sparse6 format.

.. literalinclude:: ../examples/features.py
   :language: python
   :start-after: # docs:example serialize
   :end-before: # docs:end serialize

A matrix defines a representable matroid, and ``matroid_tutte_polynomial``
returns its Tutte polynomial. ``multivariate_tutte`` assigns a weight to each
edge. For an alternating link, ``jones_polynomial`` specializes the Tutte
polynomial of the Tait graph.

``tutte_equivalence_classes`` groups small graphs by Tutte polynomial, and
``is_tutte_unique`` checks uniqueness within explicit search limits.

The command-line interface is installed as ``tuttepoly``.

See :doc:`../api/compute`, :doc:`../api/serialize`, :doc:`../api/matroid`,
:doc:`../api/multivariate`, :doc:`../api/jones`, :doc:`../api/treewidth`,
and :doc:`../api/cli`.
