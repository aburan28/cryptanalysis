#!/usr/bin/env python3
"""Exact bitangent recovery for a smooth plane quartic over a finite field.

The recovery uses the binary-quartic square conditions in the affine line
chart ``a*X + b*Y + Z = 0``, eliminates ``b`` with a Sylvester resultant,
factors the resulting univariate polynomial, and checks every recovered line
by direct restriction to the quartic.  The line at infinity and the remaining
``a*X + Y = 0`` chart are handled separately.

This module discovers *unlabelled* bitangents.  It deliberately does not pick
an Aronhold system, attach theta characteristics, or claim a Jacobian map.
Those are separate marking and correspondence obligations.
"""
from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path


ROOT = Path(__file__).parents[1]
if "finite_field_theta" in sys.modules:
    ft = sys.modules["finite_field_theta"]
else:
    SPEC = importlib.util.spec_from_file_location(
        "finite_field_theta", ROOT / "src" / "finite_field_theta.py"
    )
    ft = importlib.util.module_from_spec(SPEC)
    assert SPEC.loader is not None
    sys.modules["finite_field_theta"] = ft
    SPEC.loader.exec_module(ft)


def _bivariate_add(left, right):
    output = dict(left)
    for monomial, coefficient in right.items():
        output[monomial] = output.get(monomial, 0) + coefficient
        if not output[monomial]:
            del output[monomial]
    return output


def _bivariate_scale(polynomial, scalar):
    return {
        monomial: scalar * coefficient
        for monomial, coefficient in polynomial.items()
        if scalar * coefficient
    }


def _bivariate_multiply(left, right):
    output = {}
    for (left_a, left_b), left_coefficient in left.items():
        for (right_a, right_b), right_coefficient in right.items():
            monomial = (left_a + right_a, left_b + right_b)
            output[monomial] = (
                output.get(monomial, 0)
                + left_coefficient * right_coefficient
            )
    return {monomial: coefficient for monomial, coefficient in output.items() if coefficient}


def square_equations(quartic, field):
    """Return the two equations for a binary quartic to be a square.

    The input line is ``a*X + b*Y + Z = 0``.  Restricting the ternary
    quartic gives coefficients ``A..E``.  A characteristic-not-2 binary
    quartic is a square precisely when the returned equations vanish, subject
    to the direct verification performed after root recovery.
    """
    coefficients = [{} for _ in range(5)]
    for (x_degree, y_degree, z_degree), coefficient in quartic.items():
        for x_from_z in range(z_degree + 1):
            monomial = (x_from_z, z_degree - x_from_z)
            y_total = y_degree + z_degree - x_from_z
            coefficients[y_total][monomial] = (
                coefficients[y_total].get(monomial, field.zero)
                + coefficient
                * ((-1) ** z_degree)
                * math.comb(z_degree, x_from_z)
            )
    leading, cubic, quadratic, linear, constant = coefficients
    discriminant_part = _bivariate_add(
        _bivariate_scale(_bivariate_multiply(leading, quadratic), 4),
        _bivariate_scale(_bivariate_multiply(cubic, cubic), -1),
    )
    first = _bivariate_add(
        _bivariate_multiply(cubic, discriminant_part),
        _bivariate_scale(
            _bivariate_multiply(_bivariate_multiply(leading, leading), linear),
            -8,
        ),
    )
    second = _bivariate_add(
        _bivariate_multiply(discriminant_part, discriminant_part),
        _bivariate_scale(
            _bivariate_multiply(
                _bivariate_multiply(_bivariate_multiply(leading, leading), leading),
                constant,
            ),
            -64,
        ),
    )
    return first, second


def _coefficients_by_second_variable(polynomial, field):
    degree = max(second for _, second in polynomial)
    output = [[field.zero] for _ in range(degree + 1)]
    for (first, second), coefficient in polynomial.items():
        output[second] += [field.zero] * max(0, first + 1 - len(output[second]))
        output[second][first] += coefficient
    return [ft.univariate_trim(coefficient) for coefficient in output]


def _polynomial_determinant(matrix, field):
    size = len(matrix)
    states = {0: [field.one]}
    for row in range(size):
        next_states = {}
        for mask, value in states.items():
            for column in range(size):
                if mask >> column & 1 or not matrix[row][column]:
                    continue
                term = ft.univariate_mul(value, matrix[row][column])
                if (mask >> (column + 1)).bit_count() & 1:
                    term = [-coefficient for coefficient in term]
                next_mask = mask | 1 << column
                next_states[next_mask] = ft.univariate_add(
                    next_states.get(next_mask, []), term
                )
        states = next_states
    return ft.univariate_trim(states[(1 << size) - 1])


def resultant(first, second, field):
    """Sylvester resultant in the second bivariate variable."""
    first = _coefficients_by_second_variable(first, field)
    second = _coefficients_by_second_variable(second, field)
    first_degree, second_degree = len(first) - 1, len(second) - 1
    size = first_degree + second_degree
    columns = []
    for shift in range(second_degree):
        columns.append([[]] * shift + first + [[]] * (size - shift - len(first)))
    for shift in range(first_degree):
        columns.append([[]] * shift + second + [[]] * (size - shift - len(second)))
    return _polynomial_determinant(
        [[columns[column][row] for column in range(size)] for row in range(size)],
        field,
    )


class FlintRootFinder:
    """Exact univariate root extraction for the experiment's prime extensions."""

    def __init__(self):
        self._contexts = {}

    def roots(self, polynomial, field):
        import flint

        key = id(field)
        if key not in self._contexts:
            integers = flint.fmpz_mod_poly_ctx(field.p)
            finite_field = flint.fq_default_ctx(
                modulus=integers(list(field.modulus)),
                var="z",
                fq_type="FQ",
                check_prime=False,
                check_modulus=False,
            )
            self._contexts[key] = (finite_field, flint.fq_default_poly_ctx(finite_field))
        finite_field, polynomials = self._contexts[key]
        encoded = polynomials(
            [finite_field(list(coefficient.coeffs)) for coefficient in polynomial]
        )
        output = []
        for root, _multiplicity in encoded.roots():
            coefficients = [int(value) for value in root.to_list()]
            output.append(
                field.e(coefficients + [0] * (field.degree - len(coefficients)))
            )
        return output


def _evaluate_first_variable(polynomial, value, field):
    degree = max(second for _, second in polynomial)
    output = [field.zero] * (degree + 1)
    for (first, second), coefficient in polynomial.items():
        output[second] += coefficient * value**first
    return ft.univariate_trim(output)


def normalize_line(line, field):
    for coefficient in reversed(line):
        if coefficient:
            inverse = coefficient.inverse()
            return tuple(value * inverse for value in line)
    raise ValueError("zero projective line")


def recover_affine_lines(quartic, field, root_finder=None):
    root_finder = root_finder or FlintRootFinder()
    first, second = square_equations(quartic, field)
    elimination = resultant(first, second, field)
    lines = set()
    first_roots = root_finder.roots(elimination, field)
    for first_root in first_roots:
        common = ft.univariate_gcd(
            _evaluate_first_variable(first, first_root, field),
            _evaluate_first_variable(second, first_root, field),
        )
        for second_root in root_finder.roots(common, field):
            line = normalize_line((first_root, second_root, field.one), field)
            if ft.line_is_bitangent(quartic, line, field):
                lines.add(line)
    return lines, {
        "resultant_degree": len(elimination) - 1,
        "distinct_resultant_roots": len(set(first_roots)),
    }


def recover_infinite_lines(quartic, field, root_finder=None):
    root_finder = root_finder or FlintRootFinder()
    lines = set()
    x_equals_zero = (field.one, field.zero, field.zero)
    if ft.line_is_bitangent(quartic, x_equals_zero, field):
        lines.add(x_equals_zero)

    # Restrict to F(s, -a*s, t), leaving polynomial coefficients in a.
    coefficients = [[] for _ in range(5)]
    for (_x_degree, y_degree, z_degree), coefficient in quartic.items():
        if len(coefficients[z_degree]) <= y_degree:
            coefficients[z_degree] += [field.zero] * (
                y_degree + 1 - len(coefficients[z_degree])
            )
        coefficients[z_degree][y_degree] += coefficient * ((-1) ** y_degree)
    leading, cubic, quadratic, linear, constant = coefficients
    discriminant_part = ft.univariate_add(
        [4 * value for value in ft.univariate_mul(leading, quadratic)],
        [-value for value in ft.univariate_mul(cubic, cubic)],
    )
    first = ft.univariate_add(
        ft.univariate_mul(cubic, discriminant_part),
        [
            -8 * value
            for value in ft.univariate_mul(
                ft.univariate_mul(leading, leading), linear
            )
        ],
    )
    second = ft.univariate_add(
        ft.univariate_mul(discriminant_part, discriminant_part),
        [
            -64 * value
            for value in ft.univariate_mul(
                ft.univariate_mul(ft.univariate_mul(leading, leading), leading),
                constant,
            )
        ],
    )
    for first_root in root_finder.roots(ft.univariate_gcd(first, second), field):
        line = normalize_line((first_root, field.one, field.zero), field)
        if ft.line_is_bitangent(quartic, line, field):
            lines.add(line)
    return lines


def recover_all_bitangents(quartic, field, root_finder=None):
    """Recover and independently verify all bitangents visible over ``field``."""
    root_finder = root_finder or FlintRootFinder()
    affine, elimination = recover_affine_lines(quartic, field, root_finder)
    infinite = recover_infinite_lines(quartic, field, root_finder)
    lines = affine | infinite
    if not all(ft.line_is_bitangent(quartic, line, field) for line in lines):
        raise AssertionError("recovered line failed direct bitangent verification")
    return lines, {
        **elimination,
        "affine_line_count": len(affine),
        "infinite_line_count": len(infinite),
        "distinct_projective_line_count": len(lines),
    }
