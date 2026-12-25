"""Chromatic and flow roots, with optional plotting."""
from __future__ import annotations
from typing import Any
from pathlib import Path
import numpy as np
import sympy as sp
from tuttepoly.graph import Multigraph, from_networkx
from tuttepoly.specialize import chromatic_polynomial, flow_polynomial
ROOT_IMAG_TOLERANCE = 1e-08

def chromatic_roots(graph: Any, real_only: bool=False, algorithm: str='deletion') -> list[complex]:
    """Return the roots of the chromatic polynomial.

    A root is treated as real when the absolute value of its imaginary part
    is at most ``ROOT_IMAG_TOLERANCE``. A graph with a loop has chromatic
    polynomial 0, and this function raises ``ValueError``.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    if internal.loop_count():
        raise ValueError('a graph with a loop has chromatic polynomial 0')
    polynomial = chromatic_polynomial(internal, algorithm=algorithm)
    return _roots_of(polynomial, real_only=real_only)

def flow_roots(graph: Any, real_only: bool=False, algorithm: str='deletion') -> list[complex]:
    """Return the roots of the nowhere-zero flow polynomial.

    A root is treated as real when the absolute value of its imaginary part
    is at most ``ROOT_IMAG_TOLERANCE``. A graph with a bridge has flow
    polynomial 0, and this function raises ``ValueError``.
    """
    internal = graph if isinstance(graph, Multigraph) else from_networkx(graph)
    if internal.bridges():
        raise ValueError('a graph with a bridge has flow polynomial 0')
    polynomial = flow_polynomial(internal, algorithm=algorithm)
    if sp.expand(polynomial) == 0:
        raise ValueError('the flow polynomial is zero')
    return _roots_of(polynomial, real_only=real_only)

def plot_roots(roots: Any, path: Any) -> Path:
    """Write a PNG scatter plot of roots in the complex plane.

    Plotting needs the optional ``plot`` extra. If matplotlib is not
    installed, this function raises ``ImportError``.
    """
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise ImportError('plot_roots requires matplotlib; install the optional plot extra') from exc
    target = Path(path)
    figure, axis = plt.subplots()
    real = [complex(root).real for root in roots]
    imag = [complex(root).imag for root in roots]
    axis.scatter(real, imag)
    axis.set_xlabel('real part')
    axis.set_ylabel('imaginary part')
    axis.axhline(0, color='0.7', linewidth=0.8)
    axis.axvline(0, color='0.7', linewidth=0.8)
    figure.savefig(target)
    plt.close(figure)
    return target

def _roots_of(polynomial: Any, real_only: bool) -> list[complex]:
    symbol = _polynomial_symbol(polynomial)
    expanded = sp.Poly(sp.expand(polynomial), symbol)
    if expanded.is_zero:
        raise ValueError('the zero polynomial has no isolated roots')
    coefficients = [complex(value) for value in expanded.all_coeffs()]
    raw = np.roots(coefficients) if len(coefficients) > 1 else np.array([], dtype=complex)
    roots = [complex(value) for value in raw]
    cleaned = []
    for root in roots:
        if abs(root.imag) <= ROOT_IMAG_TOLERANCE:
            cleaned.append(complex(root.real, 0.0))
        else:
            cleaned.append(root)
    if real_only:
        cleaned = [root for root in cleaned if root.imag == 0.0]
    cleaned.sort(key=lambda root: (root.real, root.imag))
    return cleaned

def _polynomial_symbol(polynomial: Any) -> Any:
    symbols = sorted(sp.expand(polynomial).free_symbols, key=str)
    if not symbols:
        raise ValueError('a nonzero constant polynomial has no roots')
    if len(symbols) != 1:
        raise ValueError('root finding expects a univariate polynomial')
    return symbols[0]
