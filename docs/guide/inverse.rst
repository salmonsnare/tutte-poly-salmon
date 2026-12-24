Inverse search
==============

``graphs_from_tutte`` reads necessary invariants from a candidate
polynomial and raises :class:`~tuttepoly.inverse.InvalidTuttePolynomial`
when those checks fail. It then recognises forests, cycles, complete
graphs, bundles, theta graphs, and wheels, and searches connected
multigraphs within the vertex and edge limits.

The result lists non-isomorphic matches and states whether the search was
exhaustive within the limits or stopped early.

.. literalinclude:: ../examples/inverse.py
   :language: python
   :start-after: # docs:example inverse
   :end-before: # docs:end inverse

``tutte_equivalent_pairs`` groups small graphs by Tutte polynomial and
returns non-isomorphic pairs.

See :doc:`../api/inverse`.
