"""Sphinx configuration for the English tutte-poly-salmon documentation."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import tuttepoly

project = "tutte-poly-salmon"
author = "Tadachika Oki"
copyright = "2026, Tadachika Oki"
release = tuttepoly.__version__
version = tuttepoly.__version__

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
    "sphinx.ext.intersphinx",
]

exclude_patterns = ["_build", "Thumbs.db", ".DS_Store", "examples"]
language = "en"

html_theme = "furo"
html_static_path = []
html_title = "tutte-poly-salmon"

autodoc_member_order = "bysource"
autodoc_typehints = "description"
napoleon_numpy_docstring = True
napoleon_google_docstring = False
napoleon_use_rtype = False

intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "numpy": ("https://numpy.org/doc/stable/", None),
    "sympy": ("https://docs.sympy.org/latest/", None),
    "networkx": ("https://networkx.org/documentation/stable/", None),
}
