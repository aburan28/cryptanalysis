#!/usr/bin/env python3
"""Exact target-conditioned polynomial elimination on one toy factor pool."""

from collections import Counter
import gzip
import json
from pathlib import Path

from sympy import Poly, expand, groebner, symbols

from polynomial_cornacchia_control import kernel_vector
from toy_jacobian import GenusTwo


PRIME = 31
FACTOR_DEGREE = 4
SOURCE = Path(__file__).with_name("compact_root_factor_selector.json.gz")


def expression(coefficients, x):
    return sum(value * x**index for index, value in enumerate(coefficients))


def section_coordinates(curve, roots, ys, target):
    u, v = target
    if len(u) != 3 or any(curve.poly.evaluate(u, x) == 0 for x in roots):
        return None
    rows = [
        [
            (y - curve.poly.evaluate(v, x)) % curve.p,
            -curve.poly.evaluate(u, x) % curve.p,
            -x * curve.poly.evaluate(u, x) % curve.p,
        ]
        for x, y in zip(roots, ys, strict=True)
    ]
    nullity, vector = kernel_vector(rows, curve.p)
    if nullity != 1 or vector[2] == 0:
        return None
    inverse = pow(vector[2], -1, curve.p)
    b, c, top = [value * inverse % curve.p for value in vector]
    if top != 1 or not b:
        return None
    return b, c


def select_target(curve, source):
    for factor in source["factors"]:
        roots = tuple(factor["roots"])
        for signed in factor["signing_targets"]:
            ys = tuple(signed["ys"])
            total = curve.identity
            for x, y in zip(roots, ys, strict=True):
                total = curve.add(total, curve.point_divisor(x, y))
            target = curve.neg(total)
            coordinates = section_coordinates(curve, roots, ys, target)
            if coordinates is not None:
                return roots, ys, target, coordinates
    raise AssertionError("no regular normalized target in frozen source")


def symbolic_system(curve, pool, target):
    x, b, c = symbols("x b c")
    u, v = target
    w = curve.poly.exact_quotient(
        curve.poly.sub(curve.coefficients, curve.poly.mul(v, v)), u
    )
    u_x, v_x, w_x = (expression(item, x) for item in (u, v, w))
    norm = expand(w_x * b**2 - 2 * v_x * b * (c + x) - u_x * (c + x)**2)
    selector = Poly(-norm, x)
    if selector.degree() != FACTOR_DEGREE or selector.LC() != 1:
        raise AssertionError("normalized section did not give monic degree four")
    coefficients = [selector.nth(index) for index in range(FACTOR_DEGREE)]
    pool_poly = (1,)
    for root in pool:
        pool_poly = curve.poly.mul(pool_poly, (-root % curve.p, 1))
    powers = []
    for index in range(len(pool_poly)):
        if index < FACTOR_DEGREE:
            powers.append([1 if column == index else 0 for column in range(FACTOR_DEGREE)])
            continue
        previous = powers[-1]
        high = previous[-1]
        powers.append([
            expand((previous[column - 1] if column else 0) - high * coefficients[column])
            for column in range(FACTOR_DEGREE)
        ])
    remainder = [
        Poly(
            expand(sum(pool_poly[index] * powers[index][column]
                       for index in range(len(pool_poly)))),
            b, c, modulus=curve.p,
        )
        for column in range(FACTOR_DEGREE)
    ]
    basis = groebner(remainder, b, c, modulus=curve.p, order="lex")
    return (b, c), coefficients, pool_poly, remainder, basis


def solution_from_coordinates(curve, pool, target, coefficients, b_value, c_value, variables):
    b, c = variables
    u_selector = tuple(
        int(value.subs({b: b_value, c: c_value})) % curve.p
        for value in coefficients
    ) + (1,)
    roots = tuple(x for x in pool if curve.poly.evaluate(u_selector, x) == 0)
    if len(roots) != FACTOR_DEGREE:
        return None
    if curve.poly.rem(
        _product_from_roots(curve, pool), u_selector
    ):
        return None
    target_u, target_v = target
    ys = tuple(
        (curve.poly.evaluate(target_v, x)
         + curve.poly.evaluate(target_u, x) * (c_value + x) * pow(b_value, -1, curve.p))
        % curve.p for x in roots
    )
    if any(y * y % curve.p != curve.f(x) for x, y in zip(roots, ys, strict=True)):
        raise AssertionError("eliminated section selected a non-curve point")
    total = curve.identity
    for x, y in zip(roots, ys, strict=True):
        total = curve.add(total, curve.point_divisor(x, y))
    if total != curve.neg(target):
        raise AssertionError("eliminated section missed the target")
    return {"b": b_value, "c": c_value, "u": u_selector, "roots": roots, "ys": ys}


def _product_from_roots(curve, roots):
    result = (1,)
    for root in roots:
        result = curve.poly.mul(result, (-root % curve.p, 1))
    return result


def main():
    source = json.loads(gzip.decompress(SOURCE.read_bytes()))
    fixture = next(item for item in source["fixtures"] if item["prime"] == PRIME)
    panel = next(item for item in fixture["degrees"] if item["degree"] == FACTOR_DEGREE)
    curve = GenusTwo(PRIME)
    pool = tuple(fixture["split_roots"])
    planted_roots, planted_ys, target, planted_coordinates = select_target(curve, panel)
    variables, coefficients, pool_poly, remainder, basis = symbolic_system(curve, pool, target)
    b, c = variables
    expected = tuple(
        int(value.subs({b: planted_coordinates[0], c: planted_coordinates[1]})) % PRIME
        for value in coefficients
    ) + (1,)
    if expected != _product_from_roots(curve, planted_roots):
        raise AssertionError("planted section selector differs from its roots")

    solutions = []
    for b_value in range(1, PRIME):
        for c_value in range(PRIME):
            zero = all(poly.eval({b: b_value, c: c_value}) % PRIME == 0 for poly in remainder)
            basis_zero = all(poly.eval({b: b_value, c: c_value}) % PRIME == 0 for poly in basis.polys)
            if zero != basis_zero:
                raise AssertionError("Groebner basis zero set mismatch")
            if zero:
                item = solution_from_coordinates(
                    curve, pool, target, coefficients, b_value, c_value, variables
                )
                if item is None:
                    raise AssertionError("remainder zero lacked four split roots")
                solutions.append(item)
    expected_signings = Counter()
    for factor in panel["factors"]:
        roots = tuple(factor["roots"])
        for signed in factor["signing_targets"]:
            ys = tuple(signed["ys"])
            total = curve.identity
            for x, y in zip(roots, ys, strict=True):
                total = curve.add(total, curve.point_divisor(x, y))
            if total == curve.neg(target):
                coordinates = section_coordinates(curve, roots, ys, target)
                if coordinates is not None:
                    expected_signings[(roots, ys)] += 1
    actual_signings = Counter((tuple(row["roots"]), tuple(row["ys"])) for row in solutions)
    if actual_signings != expected_signings:
        raise AssertionError("target-conditioned solver missed a chart signing")
    result = {
        "protocol": "target_factor_elimination_protocol.md",
        "prime": PRIME,
        "pool": pool,
        "pool_polynomial": pool_poly,
        "factor_degree": FACTOR_DEGREE,
        "parent_factor_count": panel["factor_count"],
        "parent_signings": panel["signings"],
        "selected_target_negative_class": target,
        "planted_roots": planted_roots,
        "planted_ys": planted_ys,
        "planted_b_c": planted_coordinates,
        "selector_coefficients": [str(value) for value in coefficients],
        "remainder_equations": [str(poly.as_expr()) for poly in remainder],
        "groebner_basis": [str(poly.as_expr()) for poly in basis.polys],
        "remainder_max_total_degree": max(poly.total_degree() for poly in remainder),
        "groebner_max_total_degree": max(poly.total_degree() for poly in basis.polys),
        "groebner_total_terms": sum(len(poly.terms()) for poly in basis.polys),
        "field_grid_pairs_checked": (PRIME - 1) * PRIME,
        "target_signings_in_normalized_chart": len(solutions),
        "solutions": solutions,
        "algorithm_claimed": False,
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
