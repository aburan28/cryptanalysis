#!/usr/bin/env python3
"""Frozen signed-versus-unsigned genus-two elimination control."""

from collections import Counter
from itertools import combinations
import json

from sympy import Poly, expand, groebner, symbols
import sympy.polys.groebnertools as groebnertools
from sympy.polys import polyconfig

from polynomial_cornacchia_control import kernel_vector
from toy_jacobian import GenusTwo


P = 31
M = 4
K = 9
PROTOCOL = "unique_thinning_elimination_protocol.md"


def expression(coefficients, x):
    return sum(value * x**index for index, value in enumerate(coefficients))


def point_sum(curve, indices, points):
    result = curve.identity
    for index in indices:
        x, y = points[index]
        result = curve.add(result, curve.point_divisor(x, y))
    return result


def chart_coordinates(curve, points, indices, target):
    u, v = target
    if len(u) != 3 or any(curve.poly.evaluate(u, points[i][0]) == 0 for i in indices):
        return None
    rows = []
    for i in indices:
        x, y = points[i]
        rows.append([
            (y - curve.poly.evaluate(v, x)) % P,
            -curve.poly.evaluate(u, x) % P,
            -x * curve.poly.evaluate(u, x) % P,
        ])
    nullity, vector = kernel_vector(rows, P)
    if nullity != 1 or vector[2] == 0:
        return None
    inverse = pow(vector[2], -1, P)
    b, c, leading = (value * inverse % P for value in vector)
    return (b, c) if b and leading == 1 else None


def select_panel(curve):
    roots = tuple(x for x in range(P) if curve.f(x) and curve.sqrt(curve.f(x)) is not None)[:K]
    if len(roots) != K:
        raise AssertionError("fewer than nine unramified split roots")
    points = tuple((x, min(curve.roots(x))) for x in roots)
    subsets = tuple(combinations(range(K), M))
    sums = {indices: point_sum(curve, indices, points) for indices in subsets}
    counts = Counter(sums.values())
    for indices in subsets:
        if counts[sums[indices]] != 1:
            continue
        target = curve.neg(sums[indices])
        coordinates = chart_coordinates(curve, points, indices, target)
        if coordinates is not None:
            return points, indices, target, coordinates, counts
    raise AssertionError("no unique regular target under the frozen selection rule")


def system(curve, points, target):
    x, b, c = symbols("x b c")
    u, v = target
    w = curve.poly.exact_quotient(
        curve.poly.sub(curve.coefficients, curve.poly.mul(v, v)), u
    )
    u_x, v_x, w_x = (expression(item, x) for item in (u, v, w))
    norm = expand(w_x * b**2 - 2 * v_x * b * (c + x) - u_x * (c + x)**2)
    selector = Poly(-norm, x)
    if selector.degree() != M or selector.LC() != 1:
        raise AssertionError("normalization did not give monic degree four")
    coeffs = [Poly(selector.nth(i), b, c, modulus=P) for i in range(M)]
    one = Poly(1, b, c, modulus=P)
    selector_coeffs = coeffs + [one]
    pool = (1,)
    for abscissa, _ in points:
        pool = curve.poly.mul(pool, (-abscissa % P, 1))
    remainder = [Poly(value, b, c, modulus=P) for value in pool]
    quotient = [Poly(0, b, c, modulus=P) for _ in range(K - M + 1)]
    for shift in range(K - M, -1, -1):
        factor = remainder[shift + M]
        quotient[shift] = factor
        for degree, coefficient in enumerate(selector_coeffs):
            remainder[shift + degree] -= factor * coefficient
    if any(remainder[M:]):
        raise AssertionError("symbolic division left a high remainder")
    unsigned = remainder[:M]
    signed = unsigned[:]
    for abscissa, ordinate in points:
        quotient_value = sum(
            (coefficient * pow(abscissa, degree, P) for degree, coefficient in enumerate(quotient)),
            Poly(0, b, c, modulus=P),
        )
        value = Poly(
            b * (ordinate - curve.poly.evaluate(v, abscissa))
            - curve.poly.evaluate(u, abscissa) * (c + abscissa),
            b, c, modulus=P,
        )
        signed.append(quotient_value * value)
    return (b, c), coeffs, pool, unsigned, signed


def measured_basis(equations, variables):
    metrics = {"s_pairs": 0, "max_raw_s_degree": 0, "max_raw_s_terms": 0}
    original = groebnertools.spoly

    def tracked(left, right, ring):
        result = original(left, right, ring)
        terms = result.terms()
        metrics["s_pairs"] += 1
        metrics["max_raw_s_terms"] = max(metrics["max_raw_s_terms"], len(terms))
        metrics["max_raw_s_degree"] = max(
            metrics["max_raw_s_degree"],
            max((sum(monomial) for monomial, _ in terms), default=0),
        )
        return result

    groebnertools.spoly = tracked
    try:
        with polyconfig.using(groebner="buchberger"):
            basis = groebner(equations, *variables, modulus=P, order="lex")
    finally:
        groebnertools.spoly = original
    metrics.update({
        "input_equations": len(equations),
        "input_total_terms": sum(len(poly.terms()) for poly in equations),
        "input_max_total_degree": max(poly.total_degree() for poly in equations),
        "basis": [str(poly.as_expr()) for poly in basis.polys],
        "basis_total_terms": sum(len(poly.terms()) for poly in basis.polys),
    })
    return basis, metrics


def grid_zero_set(equations, variables):
    b, c = variables
    return [
        (b_value, c_value)
        for b_value in range(1, P)
        for c_value in range(P)
        if all(poly.eval({b: b_value, c: c_value}) % P == 0 for poly in equations)
    ]


def main():
    curve = GenusTwo(P)
    points, planted, target, planted_coordinates, counts = select_panel(curve)
    variables, coeffs, pool, unsigned, signed = system(curve, points, target)
    for label, equations in (("unsigned", unsigned), ("signed", signed)):
        if any(poly.eval(dict(zip(variables, planted_coordinates, strict=True))) % P
               for poly in equations):
            raise AssertionError(f"planted coordinates fail {label} equations")
    unsigned_basis, unsigned_metrics = measured_basis(unsigned, variables)
    signed_basis, signed_metrics = measured_basis(signed, variables)
    unsigned_zeros = grid_zero_set(unsigned, variables)
    signed_zeros = grid_zero_set(signed, variables)
    if unsigned_zeros != grid_zero_set(unsigned_basis.polys, variables):
        raise AssertionError("unsigned basis and source equations disagree")
    if signed_zeros != grid_zero_set(signed_basis.polys, variables):
        raise AssertionError("signed basis and source equations disagree")
    if signed_zeros != [planted_coordinates]:
        raise AssertionError("signed zero set does not equal the planted chart point")
    if counts[curve.neg(target)] != 1:
        raise AssertionError("signed base target is not unique")
    for b_value, c_value in signed_zeros:
        factor = tuple(int(poly.eval({variables[0]: b_value, variables[1]: c_value})) % P
                       for poly in coeffs) + (1,)
        indices = tuple(i for i, (x, _) in enumerate(points)
                        if curve.poly.evaluate(factor, x) == 0)
        if indices != planted or point_sum(curve, indices, points) != curve.neg(target):
            raise AssertionError("signed algebra did not replay to the target")
    print(json.dumps({
        "protocol": PROTOCOL,
        "prime": P,
        "points": points,
        "length": M,
        "planted_indices": planted,
        "planted_coordinates": planted_coordinates,
        "negative_target": target,
        "pool_polynomial": pool,
        "unique_signed_targets": sum(count == 1 for count in counts.values()),
        "unsigned_field_zeros": unsigned_zeros,
        "signed_field_zeros": signed_zeros,
        "unsigned": unsigned_metrics,
        "signed": signed_metrics,
        "finite_prediction_passed": (
            2 * signed_metrics["s_pairs"] <= unsigned_metrics["s_pairs"]
            and signed_metrics["max_raw_s_terms"] <= unsigned_metrics["max_raw_s_terms"]
        ),
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
