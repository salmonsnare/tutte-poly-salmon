Installation
============

tutte-poly-salmon requires Python 3.10 or newer. From a checkout:

.. code-block:: bash

   pip install -e .
   pip install -e ".[test]"
   pip install -e ".[docs]"

The runtime dependencies are NetworkX, SymPy, and NumPy. The ``test`` extra
installs pytest and mypy. The ``docs`` extra installs Sphinx and the Furo
theme. The optional ``plot`` extra installs matplotlib for ``plot_roots``.

Build the HTML documentation with:

.. code-block:: bash

   bash docs/build.sh

The script runs every documentation example and then builds the pages with
warnings treated as errors.
