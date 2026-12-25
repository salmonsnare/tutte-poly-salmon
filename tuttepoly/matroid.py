"""Tutte polynomials of matroids given by matrices."""

from __future__ import annotations
from typing import Any

import sympy as sp

from tuttepoly.poly import TuttePolynomial, poly_add, poly_monomial, poly_mul, poly_one


def matroid_tutte_polynomial(matrix: Any, field: str = "QQ") -> TuttePolynomial:
    """Return the Tutte polynomial of the column matroid of ``matrix``.

    Parameters
    ----------
    matrix :
        A SymPy matrix, or a sequence of columns. Each column is one ground-set
        element.
    field : str, default ``"QQ"``
        ``"QQ"`` or a prime field written as ``"GF(p)"`` or an integer prime.

    Returns
    -------
    TuttePolynomial
    """
    columns, modulus = _columns(matrix, field)
    table = _matroid_deletion(columns, modulus, {})
    return TuttePolynomial(table)


def matrix_rank(matrix: Any, field: str = "QQ") -> int:
    """Return the column rank of ``matrix`` over the chosen field."""
    columns, modulus = _columns(matrix, field)
    return _rank(columns, modulus)


def _columns(matrix: Any, field: Any) -> Any:
    modulus = _modulus(field)
    if isinstance(matrix, sp.MatrixBase):
        rows = matrix.tolist()
        columns = [list(column) for column in zip(*rows)] if rows else []
    else:
        columns = [list(column) for column in matrix]
    if not columns:
        return [], modulus
    height = len(columns[0])
    cleaned = []
    for column in columns:
        if len(column) != height:
            raise ValueError("matrix columns must have the same length")
        cleaned.append([_entry(value, modulus) for value in column])
    return cleaned, modulus


def _modulus(field: Any) -> Any:
    if field in ("QQ", "Q", None):
        return None
    if isinstance(field, int):
        prime = field
    elif isinstance(field, str) and field.startswith("GF(") and field.endswith(")"):
        prime = int(field[3:-1])
    else:
        raise ValueError("field must be QQ or GF(p)")
    if prime < 2 or not sp.isprime(prime):
        raise ValueError("GF(p) requires a prime modulus")
    return prime


def _entry(value: Any, modulus: Any) -> Any:
    number = sp.sympify(value)
    if modulus is None:
        if not number.is_rational:
            raise ValueError("matrix entries must be rational")
        return sp.Rational(number)
    if not number.is_integer:
        raise ValueError("matrix entries over GF(p) must be integers")
    return int(number) % modulus


def _rank(columns: Any, modulus: Any) -> int:
    if not columns:
        return 0
    rows = [list(row) for row in zip(*columns)]
    height = len(rows)
    width = len(columns)
    rank = 0
    row = 0
    for col in range(width):
        pivot = None
        for candidate in range(row, height):
            if not _is_zero(rows[candidate][col], modulus):
                pivot = candidate
                break
        if pivot is None:
            continue
        rows[row], rows[pivot] = rows[pivot], rows[row]
        pivot_value = rows[row][col]
        for candidate in range(height):
            if candidate == row or _is_zero(rows[candidate][col], modulus):
                continue
            factor = _divide(rows[candidate][col], pivot_value, modulus)
            for j in range(col, width):
                rows[candidate][j] = _sub(rows[candidate][j], _mul(factor, rows[row][j], modulus), modulus)
        rank += 1
        row += 1
        if row == height:
            break
    return rank


def _matroid_deletion(columns: Any, modulus: Any, cache: Any) -> Any:
    key = _column_key(columns, modulus)
    if key in cache:
        return cache[key]
    if not columns:
        cache[key] = poly_one()
        return cache[key]

    loops = [index for index in range(len(columns)) if _rank([columns[index]], modulus) == 0]
    if loops:
        rest = [column for index, column in enumerate(columns) if index not in set(loops)]
        result = poly_mul(poly_monomial(y_power=len(loops)), _matroid_deletion(rest, modulus, cache))
        cache[key] = result
        return result

    full = _rank(columns, modulus)
    coloops = []
    for index in range(len(columns)):
        rest = columns[:index] + columns[index + 1 :]
        if _rank(rest, modulus) < full:
            coloops.append(index)
    if coloops:
        rest = columns[:]
        for index in reversed(coloops):
            rest = _contract(rest, index, modulus)
        result = poly_mul(poly_monomial(x_power=len(coloops)), _matroid_deletion(rest, modulus, cache))
        cache[key] = result
        return result

    deleted = _matroid_deletion(columns[1:], modulus, cache)
    contracted = _matroid_deletion(_contract(columns, 0, modulus), modulus, cache)
    result = poly_add(deleted, contracted)
    cache[key] = result
    return result


def _contract(columns: Any, index: Any, modulus: Any) -> Any:
    pivot_column = columns[index]
    pivot_row = next((row for row, value in enumerate(pivot_column) if not _is_zero(value, modulus)), None)
    if pivot_row is None:
        return [column[:] for column in columns[:index] + columns[index + 1 :]]
    reduced = []
    for col, column in enumerate(columns):
        if col == index:
            continue
        factor = _divide(column[pivot_row], pivot_column[pivot_row], modulus)
        new_column = [
            _sub(column[row], _mul(factor, pivot_column[row], modulus), modulus)
            for row in range(len(column))
            if row != pivot_row
        ]
        reduced.append(new_column)
    return reduced


def _column_key(columns: Any, modulus: Any) -> Any:
    return (modulus, tuple(tuple(str(value) for value in column) for column in columns))


def _is_zero(value: Any, modulus: Any) -> bool:
    if modulus is None:
        return bool(sp.Rational(value) == 0)
    return bool(int(value) % modulus == 0)


def _mul(left: Any, right: Any, modulus: Any) -> Any:
    if modulus is None:
        return sp.Rational(left) * sp.Rational(right)
    return (int(left) * int(right)) % modulus


def _sub(left: Any, right: Any, modulus: Any) -> Any:
    if modulus is None:
        return sp.Rational(left) - sp.Rational(right)
    return (int(left) - int(right)) % modulus


def _divide(left: Any, right: Any, modulus: Any) -> Any:
    if modulus is None:
        return sp.Rational(left) / sp.Rational(right)
    return (int(left) * pow(int(right), -1, modulus)) % modulus
