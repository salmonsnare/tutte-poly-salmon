Computing the polynomial
========================

``tutte_polynomial`` converts a NetworkX ``Graph`` or ``MultiGraph`` to the
internal multigraph type and returns a
:class:`~tuttepoly.poly.TuttePolynomial`. The default algorithm is
deletion-contraction. ``algorithm="rank"`` enumerates edge subsets and is
meant for small graphs. ``algorithm="activity"`` sums spanning-tree
activities for a chosen edge order.

.. literalinclude:: ../examples/quickstart.py
   :language: python
   :start-after: # docs:example tutte
   :end-before: # docs:end tutte

:func:`~tuttepoly.graph.from_networkx` and
:func:`~tuttepoly.graph.to_networkx` convert both ways. Parallel edges and
loops are preserved when the NetworkX graph is a ``MultiGraph``.

See :doc:`../api/compute` and :doc:`../api/graph`.
