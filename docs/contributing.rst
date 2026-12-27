Contributing
============

The repository root file ``CONTRIBUTING.md`` describes project scope,
development setup, issue reporting, and maintainer response expectations.

Tests live in ``tests/`` and run with pytest. Warnings are treated as errors:

.. code-block:: bash

   pytest -W error
   python -m mypy tuttepoly

Documentation examples live in ``docs/examples``. Each script is executed by
``docs/check_examples.py``, and the Sphinx pages include the marked regions
with ``literalinclude``. A published snippet that no longer matches the
library fails that check.

.. code-block:: bash

   python docs/check_examples.py
   python -m sphinx -W --keep-going -b html docs docs/_build/html

Docstrings use the NumPy style and are written in English. Add a guide
section when a new public operation needs a worked example, and add the
symbol to the corresponding API page.
