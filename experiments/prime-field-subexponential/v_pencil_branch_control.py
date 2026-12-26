#!/usr/bin/env python3
"""Deterministic discriminant control for fixed-genus Mumford v pencils."""

import argparse
import json
from pathlib import Path

import sympy as sp


P = 257
X, Z = sp.symbols("x z")


def evaluate(coefficients, value):
    result = 0
    for coefficient in reversed(coefficients):
        result = (result * value + coefficient) % P
    return result


def interpolate_consecutive(values):
    """Interpolate at 0, 1, ... using forward differences over F_257."""
    differences = values[:]
    newton = []
    while differences:
        newton.append(differences[0])
        differences = [
            (differences[i + 1] - differences[i]) % P
            for i in range(len(differences) - 1)
        ]

    coefficients = [0] * len(values)
    basis = [1]
    factorial = 1
    for index, difference in enumerate(newton):
        if index:
            factorial = factorial * index % P
        multiplier = difference * pow(factorial, -1, P) % P
        for power, coefficient in enumerate(basis):
            coefficients[power] = (
                coefficients[power] + multiplier * coefficient
            ) % P
        updated = [0] * (len(basis) + 1)
        for power, coefficient in enumerate(basis):
            updated[power] = (updated[power] - index * coefficient) % P
            updated[power + 1] = (updated[power + 1] + coefficient) % P
        basis = updated
    while len(coefficients) > 1 and coefficients[-1] == 0:
        coefficients.pop()
    return coefficients


def discriminant_at(n, k, z):
    polynomial = sp.Poly(X**n - X + 1 - z * z * X ** (2 * k), X, modulus=P)
    return int(polynomial.discriminant()) % P


def case(g, k):
    n = 2 * g + 1
    degree_bound = 4 * n - 4
    values = [discriminant_at(n, k, z) for z in range(degree_bound + 1)]
    coefficients = interpolate_consecutive(values)
    checks = [
        evaluate(coefficients, z) == discriminant_at(n, k, z)
        for z in range(degree_bound + 1, degree_bound + 4)
    ]
    polynomial = sp.Poly.from_list(list(reversed(coefficients)), Z, modulus=P)
    gcd_degree = None if polynomial.is_zero else int(
        polynomial.gcd(polynomial.diff()).degree()
    )
    curve = sp.Poly(X**n - X + 1, X, modulus=P)
    return {
        "g": g,
        "k": k,
        "n": n,
        "curve_smooth": curve.gcd(curve.diff()).degree() == 0,
        "degree_bound": degree_bound,
        "discriminant_degree": None if polynomial.is_zero else int(polynomial.degree()),
        "gcd_degree": gcd_degree,
        "extra_checks": checks,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rows = [case(g, k) for g in range(2, 8) for k in range(g)]
    report = {
        "field_prime": P,
        "model": "y^2=x^(2g+1)-x+1",
        "fixed_v_coefficients": 0,
        "sympy_version": sp.__version__,
        "prng": "none",
        "cases": rows,
        "all_squarefree": all(
            row["curve_smooth"] and row["gcd_degree"] == 0
            and all(row["extra_checks"])
            for row in rows
        ),
    }
    args.out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "cases": len(rows),
        "all_squarefree": report["all_squarefree"],
        "failures": [
            [row["g"], row["k"]]
            for row in rows
            if not row["curve_smooth"] or row["gcd_degree"] != 0
            or not all(row["extra_checks"])
        ],
    }, sort_keys=True))


if __name__ == "__main__":
    main()
