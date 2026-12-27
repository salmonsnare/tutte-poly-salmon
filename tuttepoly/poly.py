"""Integer coefficient polynomials in the Tutte variables ``x`` and ``y``."""
from __future__ import annotations
from typing import Any
from typing import Iterable
import numpy as np
import sympy as sp
X = sp.symbols('x')
Y = sp.symbols('y')

class TuttePolynomial:
    """Tutte polynomial stored as a SymPy expression and a coefficient matrix.

    The matrix entry ``coefficients[i, j]`` is the coefficient of ``x**i * y**j``.
    """

    def __init__(self, coefficients: dict[tuple[int, int], int] | np.ndarray[Any, Any] | sp.Poly) -> None:
        table = _as_table(coefficients)
        self._table = table
        self.coefficients = _table_to_matrix(table)
        self.expression = _table_to_expression(table)
        self.polynomial = sp.Poly(self.expression, X, Y, domain=sp.ZZ)

    @classmethod
    def from_expression(cls, expression: Any) -> TuttePolynomial:
        """Build a polynomial from a SymPy expression or a coefficient matrix."""
        return cls(expression)

    def evaluate(self, x_value: Any, y_value: Any) -> Any:
        """Evaluate the polynomial at ``(x_value, y_value)``."""
        return self.expression.subs({X: x_value, Y: y_value})

    def nonzero_coefficients(self) -> list[tuple[int, int, int]]:
        """Return nonzero coefficients as sorted triples ``(i, j, coefficient)``.

        Each coefficient is a Python ``int``. Zero rows and columns of the
        dense matrix are omitted.
        """
        triples = [(i, j, int(coeff)) for (i, j), coeff in self._table.items() if int(coeff) != 0]
        triples.sort()
        return triples

    def evaluate_integer(self, x_value: Any, y_value: Any) -> int:
        """Evaluate at an integer point and return a Python ``int``.

        Raises
        ------
        ValueError
            If either coordinate is not an integer.
        """
        x_int = _integer_point(x_value)
        y_int = _integer_point(y_value)
        total = 0
        for i, j, coeff in self.nonzero_coefficients():
            total += coeff * x_int ** i * y_int ** j
        return int(total)

    def coefficient(self, i: int, j: int) -> int:
        """Return the coefficient of ``x**i * y**j``."""
        return int(self._table.get((i, j), 0))

    def degree_x(self) -> int:
        """Degree in ``x``, or ``-1`` for the zero polynomial."""
        if not self._table:
            return -1
        return max((i for i, _j in self._table))

    def degree_y(self) -> int:
        """Degree in ``y``, or ``-1`` for the zero polynomial."""
        if not self._table:
            return -1
        return max((j for _i, j in self._table))

    def swap_variables(self) -> TuttePolynomial:
        """Return ``T(y, x)``."""
        return TuttePolynomial({(j, i): coeff for (i, j), coeff in self._table.items()})

    def __eq__(self, other: object) -> bool:
        if isinstance(other, TuttePolynomial):
            return self._table == other._table
        try:
            return self._table == TuttePolynomial.from_expression(other)._table
        except (TypeError, ValueError, sp.PolynomialError):
            return NotImplemented

    def __repr__(self) -> str:
        return f'TuttePolynomial({self.expression})'

    def table(self) -> dict[tuple[int, int], int]:
        """Sparse coefficient dictionary."""
        return dict(self._table)

def poly_one() -> dict[tuple[int, int], int]:
    """Coefficient table of the constant polynomial 1."""
    return {(0, 0): 1}

def poly_monomial(x_power: int=0, y_power: int=0, coeff: int=1) -> dict[tuple[int, int], int]:
    """Coefficient table of ``coeff * x**x_power * y**y_power``."""
    if coeff == 0:
        return {}
    return {(x_power, y_power): coeff}

def poly_add(left: dict[tuple[int, int], int], right: dict[tuple[int, int], int]) -> dict[tuple[int, int], int]:
    """Add two coefficient tables."""
    result = dict(left)
    for key, value in right.items():
        total = result.get(key, 0) + value
        if total:
            result[key] = total
        elif key in result:
            del result[key]
    return result

def poly_mul(left: dict[tuple[int, int], int], right: dict[tuple[int, int], int]) -> dict[tuple[int, int], int]:
    """Multiply two coefficient tables."""
    if not left or not right:
        return {}
    result: dict[tuple[int, int], int] = {}
    for (i1, j1), c1 in left.items():
        for (i2, j2), c2 in right.items():
            key = (i1 + i2, j1 + j2)
            result[key] = result.get(key, 0) + c1 * c2
    return {key: value for key, value in result.items() if value}

def poly_scale(table: dict[tuple[int, int], int], factor: int) -> dict[tuple[int, int], int]:
    """Multiply every coefficient by an integer."""
    if factor == 0:
        return {}
    return {key: value * factor for key, value in table.items()}

def parse_polynomial(data: Any) -> TuttePolynomial:
    """Parse a SymPy expression, a coefficient matrix, or a :class:`TuttePolynomial`.

    Parameters
    ----------
    data :
        A :class:`TuttePolynomial`, a SymPy expression in ``x`` and ``y``, a
        mapping from ``(i, j)`` to coefficients, or a two-dimensional array
        whose ``[i, j]`` entry is the coefficient of ``x**i * y**j``.

    Returns
    -------
    TuttePolynomial

    Raises
    ------
    ValueError
        If a coefficient is not an integer.
    """
    if isinstance(data, TuttePolynomial):
        return data
    return TuttePolynomial(data)

def _as_table(coefficients: Any) -> dict[tuple[int, int], int]:
    if isinstance(coefficients, TuttePolynomial):
        return coefficients.table()
    if isinstance(coefficients, sp.Poly):
        table = {}
        for monom, coeff in coefficients.as_dict().items():
            table[int(monom[0]), int(monom[1])] = _as_int(coeff)
        return {key: value for key, value in table.items() if value}
    if isinstance(coefficients, dict):
        table = {}
        for key, value in coefficients.items():
            if not (isinstance(key, tuple) and len(key) == 2):
                raise ValueError('coefficient dictionary keys must be (i, j) pairs')
            coeff = _as_int(value)
            if coeff:
                table[int(key[0]), int(key[1])] = coeff
        return table
    if isinstance(coefficients, np.ndarray):
        table = {}
        array = np.asarray(coefficients)
        if array.ndim != 2:
            raise ValueError('coefficient matrix must be two-dimensional')
        for i in range(array.shape[0]):
            for j in range(array.shape[1]):
                coeff = _as_int(array[i, j])
                if coeff:
                    table[i, j] = coeff
        return table
    expression = sp.expand(sp.sympify(coefficients))
    if expression == 0:
        return {}
    symbols = expression.free_symbols
    extra = symbols - {X, Y}
    if extra:
        raise ValueError(f'unexpected symbols in Tutte polynomial: {sorted(map(str, extra))}')
    poly = sp.Poly(expression, X, Y)
    table = {}
    for monom, coeff in poly.as_dict().items():
        table[int(monom[0]), int(monom[1])] = _as_int(coeff)
    return {key: value for key, value in table.items() if value}

def _integer_point(value: Any) -> int:
    if isinstance(value, bool):
        raise ValueError('evaluate_integer expects integer coordinates')
    if isinstance(value, int):
        return value
    number = sp.sympify(value)
    if number.is_Integer:
        return int(number)
    raise ValueError('evaluate_integer expects integer coordinates')

def _as_int(value: Any) -> int:
    number = sp.sympify(value)
    if number.is_Integer:
        return int(number)
    if number.is_Rational and number.q == 1:
        return int(number)
    raise ValueError(f'Tutte coefficients must be integers, got {value!r}')

def _table_to_matrix(table: dict[tuple[int, int], int]) -> np.ndarray[Any, Any]:
    if not table:
        return np.zeros((1, 1), dtype=object)
    max_i = max((i for i, _j in table))
    max_j = max((j for _i, j in table))
    matrix = np.zeros((max_i + 1, max_j + 1), dtype=object)
    for (i, j), coeff in table.items():
        matrix[i, j] = int(coeff)
    return matrix

def _table_to_expression(table: dict[tuple[int, int], int]) -> Any:
    if not table:
        return sp.Integer(0)
    expression = sum((coeff * X ** i * Y ** j for (i, j), coeff in table.items()))
    return sp.expand(expression)

def tables_equal(left: Iterable[Any], right: Iterable[Any]) -> bool:
    """Compare two sparse tables after dropping zeros."""
    return dict(left) == dict(right)
