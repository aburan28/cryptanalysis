#!/usr/bin/env python3
"""Frozen six-point signed-section elimination control."""

from collections import Counter
from itertools import combinations
import json
import sys

from sympy import Poly, expand, symbols

from polynomial_cornacchia_control import kernel_vector
from toy_jacobian import GenusTwo
import unique_thinning_elimination as control


P = 31
K = 11
M = 6
PROTOCOL = "unique_thinning_m6_protocol.md"


def marker(name):
    print(name, file=sys.stderr, flush=True)


def chart_coordinates(curve, points, indices, target):
    u, v = target
    if len(u) != 3 or any(curve.poly.evaluate(u, points[i][0]) == 0 for i in indices):
        return None
    rows = []
    for index in indices:
        x, y = points[index]
        a = (y - curve.poly.evaluate(v, x)) % P
        ux = curve.poly.evaluate(u, x)
        rows.append([a, a * x % P, -ux % P, -ux * x % P, -ux * x * x % P])
    nullity, vector = kernel_vector(rows, P)
    if nullity != 1 or vector[4] == 0:
        return None
    inverse = pow(vector[4], -1, P)
    return tuple(vector[index] * inverse % P for index in (0, 1, 2, 3))


def select_panel(curve):
    roots = tuple(x for x in range(P) if curve.f(x) and curve.sqrt(curve.f(x)) is not None)[:K]
    if len(roots) != K:
        raise AssertionError("fewer than eleven unramified split roots")
    points = tuple((x, min(curve.roots(x))) for x in roots)
    subsets = tuple(combinations(range(K), M))
    sums = {indices: control.point_sum(curve, indices, points) for indices in subsets}
    counts = Counter(sums.values())
    for indices in subsets:
        if counts[sums[indices]] != 1:
            continue
        target = curve.neg(sums[indices])
        coordinates = chart_coordinates(curve, points, indices, target)
        if coordinates is not None:
            return points, indices, target, coordinates, counts
    raise AssertionError("no unique regular six-point target under the frozen rule")


def system(curve, points, target):
    x, b0, b1, c0, c1 = symbols("x b0 b1 c0 c1")
    variables = (b0, b1, c0, c1)
    u, v = target
    w = curve.poly.exact_quotient(
        curve.poly.sub(curve.coefficients, curve.poly.mul(v, v)), u
    )
    u_x, v_x, w_x = (control.expression(item, x) for item in (u, v, w))
    b_x = b0 + b1 * x
    c_x = x**2 + c1 * x + c0
    selector = Poly(expand(u_x * c_x**2 + 2 * v_x * b_x * c_x - w_x * b_x**2), x)
    if selector.degree() != M or selector.LC() != 1:
        raise AssertionError("six-point selector is not monic of degree six")
    coefficients = [Poly(selector.nth(i), *variables, modulus=P) for i in range(M)]
    one = Poly(1, *variables, modulus=P)
    pool = (1,)
    for abscissa, _ in points:
        pool = curve.poly.mul(pool, (-abscissa % P, 1))
    remainder = [Poly(value, *variables, modulus=P) for value in pool]
    quotient = [Poly(0, *variables, modulus=P) for _ in range(K - M + 1)]
    for shift in range(K - M, -1, -1):
        factor = remainder[shift + M]
        quotient[shift] = factor
        for degree, coefficient in enumerate(coefficients + [one]):
            remainder[shift + degree] -= factor * coefficient
    if any(remainder[M:]):
        raise AssertionError("symbolic division left a high remainder")
    signed = remainder[:M]
    for abscissa, ordinate in points:
        quotient_value = sum(
            (coefficient * pow(abscissa, degree, P)
             for degree, coefficient in enumerate(quotient)),
            Poly(0, *variables, modulus=P),
        )
        value = Poly(
            (b0 + b1 * abscissa) * (ordinate - curve.poly.evaluate(v, abscissa))
            - curve.poly.evaluate(u, abscissa)
            * (abscissa**2 + c1 * abscissa + c0),
            *variables, modulus=P,
        )
        signed.append(quotient_value * value)
    return variables, coefficients, pool, signed


def main():
    curve = GenusTwo(P)
    points, planted, target, coordinates, counts = select_panel(curve)
    marker("panel-selected")
    variables, coefficients, pool, signed = system(curve, points, target)
    marker("equations-built")
    assignment = dict(zip(variables, coordinates, strict=True))
    if any(poly.eval(assignment) % P for poly in signed):
        raise AssertionError("planted section does not satisfy signed equations")
    selector = tuple(int(poly.eval(assignment)) % P for poly in coefficients) + (1,)
    expected = (1,)
    for index in planted:
        expected = curve.poly.mul(expected, (-points[index][0] % P, 1))
    if selector != expected:
        raise AssertionError("planted selector does not match sampled roots")
    basis, metrics = control.measured_basis(signed, variables)
    marker("signed-basis-computed")
    if any(poly.eval(assignment) % P for poly in basis.polys):
        raise AssertionError("basis does not contain the planted solution")
    if counts[curve.neg(target)] != 1:
        raise AssertionError("signed target is not unique in sampled base")
    if control.point_sum(curve, planted, points) != curve.neg(target):
        raise AssertionError("Jacobian sum did not replay to the target")
    linear_basis = all(poly.total_degree() <= 1 for poly in basis.polys)
    linear_rank = None
    if linear_basis:
        rows = [
            [int(poly.coeff_monomial(variable)) % P for variable in variables]
            for poly in basis.polys
        ]
        linear_rank = len(variables) - kernel_vector(rows, P)[0] if rows else 0
    marker("planted-and-basis-replayed")
    print(json.dumps({
        "protocol": PROTOCOL,
        "prime": P,
        "length": M,
        "pool_size": K,
        "points": points,
        "pool_polynomial": pool,
        "planted_indices": planted,
        "planted_coordinates": coordinates,
        "negative_target": target,
        "candidate_subsets": len(tuple(combinations(range(K), M))),
        "unique_signed_targets": sum(count == 1 for count in counts.values()),
        "signed": metrics,
        "basis_linear_rank": linear_rank,
        "single_geometric_chart_point_certified": linear_rank == len(variables),
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
