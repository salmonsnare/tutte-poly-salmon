Quickstart
==========

``tutte_polynomial`` accepts a NetworkX graph and returns a
:class:`~tuttepoly.poly.TuttePolynomial`.

.. literalinclude:: examples/quickstart.py
   :language: python
   :start-after: # docs:example tutte
   :end-before: # docs:end tutte

The coefficient matrix stores the coefficient of :math:`x^i y^j` at
``coefficients[i, j]``.

.. literalinclude:: examples/quickstart.py
   :language: python
   :start-after: # docs:example matrix
   :end-before: # docs:end matrix

The :doc:`user guide <guide/index>` covers specializations and inverse search.
