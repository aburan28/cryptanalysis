#!/usr/bin/env python3
"""Frozen colored-linear positive/empty controls on the m=6 panel."""

import hashlib
import json
from pathlib import Path
import sys

from sympy import Poly

from toy_jacobian import GenusTwo
import unique_thinning_elimination as control
import unique_thinning_m6 as prior


P = 31
K = 11
M = 6
PRIOR = Path(__file__).with_name("unique_thinning_m6.py")
PRIOR_SHA256 = "de73005631d343ff62ec1efa8fb8f3d45889c02ad4e771907eb158c7b9299967"
PROTOCOL = "unique_thinning_m6_colored_protocol.md"


def marker(stage):
    print(stage, file=sys.stderr, flush=True)


def color_assignment(planted, arm):
    planted = tuple(planted)
    other = tuple(i for i in range(K) if i not in planted)
    assert len(planted) == M and len(other) == K - M
    colors = [None] * K
    if arm == "positive":
        witness_colors = range(M)
        other_colors = range(K - M)
    else:
        witness_colors = (0, 0, 1, 2, 3, 4)
        other_colors = (5, 1, 2, 3, 4)
    for index, color in zip(planted, witness_colors, strict=True):
        colors[index] = color
    for index, color in zip(other, other_colors, strict=True):
        colors[index] = color
    assert tuple(colors.count(j) for j in range(M)) == (2, 2, 2, 2, 2, 1)
    return tuple(colors)


def main():
    assert len(sys.argv) == 2 and sys.argv[1] in ("positive", "empty")
    arm = sys.argv[1]
    assert hashlib.sha256(PRIOR.read_bytes()).hexdigest() == PRIOR_SHA256
    curve = GenusTwo(P)
    points, planted, target, coordinates, counts = prior.select_panel(curve)
    assert len(points) == K and len(planted) == M
    assert counts[curve.neg(target)] == 1
    colors = color_assignment(planted, arm)
    marker("panel-selected")

    variables, coefficients, _, _ = prior.system(curve, points, target)
    b0, b1, c0, c1 = variables
    u, v = target
    one = Poly(1, *variables, modulus=P)
    equations = [one for _ in range(M)]
    for i, (x, y) in enumerate(points):
        evaluation = Poly(
            (b0 + b1 * x) * (y - curve.poly.evaluate(v, x))
            - curve.poly.evaluate(u, x) * (x*x + c1*x + c0),
            *variables, modulus=P,
        )
        equations[colors[i]] *= evaluation
    assignment = dict(zip(variables, coordinates, strict=True))
    assert (all(poly.eval(assignment) % P == 0 for poly in equations)
            == (arm == "positive"))
    marker("equations-built")

    basis, metrics = control.measured_basis(equations, variables)
    marker("colored-basis-computed")
    linear_rank = None
    if arm == "positive":
        assert all(poly.eval(assignment) % P == 0 for poly in basis.polys)
        selector = tuple(int(poly.eval(assignment)) % P for poly in coefficients) + (1,)
        expected = (1,)
        for index in planted:
            expected = curve.poly.mul(expected, (-points[index][0] % P, 1))
        assert selector == expected
        assert control.point_sum(curve, planted, points) == curve.neg(target)
        if all(poly.total_degree() <= 1 for poly in basis.polys):
            rows = [[int(poly.coeff_monomial(variable)) % P for variable in variables]
                    for poly in basis.polys]
            linear_rank = len(variables) - prior.kernel_vector(rows, P)[0] if rows else 0
        assert linear_rank == len(variables)
    else:
        assert len(basis.polys) == 1 and basis.polys[0].total_degree() == 0
    marker("basis-and-target-verified")

    print(json.dumps({
        "protocol": PROTOCOL,
        "prior_sha256": PRIOR_SHA256,
        "arm": arm,
        "prime": P,
        "pool_size": K,
        "length": M,
        "points": points,
        "planted_indices": planted,
        "planted_coordinates": coordinates,
        "negative_target": target,
        "colors": colors,
        "color_class_sizes": [colors.count(j) for j in range(M)],
        "colored": metrics,
        "basis_linear_rank": linear_rank,
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
