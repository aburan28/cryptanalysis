#!/usr/bin/env python3
"""Frozen one/four-direction Hasse control on the signed panel."""

import hashlib
import json
from pathlib import Path
import sys

from sympy import Poly, symbols

from polynomial_cornacchia_control import kernel_vector
from toy_jacobian import GenusTwo
import unique_thinning_elimination as prior


P = 31
K = 9
M = 4
PANEL = Path(__file__).with_name("unique_thinning_elimination.json")
PANEL_SHA256 = "6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f"
PROTOCOL = "unique_thinning_directional_protocol.md"


def marker(stage):
    print(stage, file=sys.stderr, flush=True)


def directional_coefficients(forms, variables, direction):
    b, c = variables
    zero = Poly(0, b, c, modulus=P)
    coeffs = [Poly(1, b, c, modulus=P)] + [zero] * (M - 1)
    for form in forms:
        slope = (int(form.coeff_monomial(b)) * direction[0]
                 + int(form.coeff_monomial(c)) * direction[1]) % P
        next_coeffs = [form * coeffs[j]
                       + (coeffs[j-1] * slope if j else zero)
                       for j in range(M)]
        coeffs = next_coeffs
    return coeffs


def main():
    assert len(sys.argv) == 2 and sys.argv[1] in ("single", "four")
    arm = sys.argv[1]
    raw = PANEL.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == PANEL_SHA256
    panel = json.loads(raw)
    assert (panel["prime"], panel["length"], len(panel["points"])) == (P, M, K)
    assert tuple(panel["planted_coordinates"]) == (6, 10)
    points = tuple(tuple(point) for point in panel["points"])
    target = tuple(tuple(part) for part in panel["negative_target"])
    marker("panel-loaded")

    curve = GenusTwo(P)
    b, c = symbols("b c")
    u, v = target
    forms = [Poly(
        b * (y - curve.poly.evaluate(v, x))
        - curve.poly.evaluate(u, x) * (c + x),
        b, c, modulus=P,
    ) for x, y in points]
    normals = [(int(form.coeff_monomial(b)) % P,
                int(form.coeff_monomial(c)) % P) for form in forms]
    assert all(form != 0 for form in forms)
    valid = [(1, t) for t in range(P)
             if all((a + d*t) % P for a, d in normals if a or d)]
    assert len(valid) >= 4
    directions = valid[:1] if arm == "single" else valid[:4]
    equations = [poly for direction in directions
                 for poly in directional_coefficients(forms, (b, c), direction)]
    planted = {b: 6, c: 10}
    assert all(poly.eval(planted) % P == 0 for poly in equations)
    jacobian_rows = [
        [int(poly.diff(variable).eval(planted)) % P for variable in (b, c)]
        for poly in equations
    ]
    jacobian_rank = 2 - kernel_vector(jacobian_rows, P)[0]
    assert jacobian_rank == (1 if arm == "single" else 2)
    source_zeros = prior.grid_zero_set(equations, (b, c))
    assert source_zeros == [(6, 10)]
    marker("equations-and-grid-verified")

    basis, metrics = prior.measured_basis(equations, (b, c))
    marker("directional-basis-computed")
    basis_zeros = prior.grid_zero_set(basis.polys, (b, c))
    assert basis_zeros == source_zeros
    assert prior.point_sum(curve, panel["planted_indices"], points) == curve.neg(target)
    marker("basis-and-target-verified")

    print(json.dumps({
        "protocol": PROTOCOL,
        "arm": arm,
        "panel_sha256": PANEL_SHA256,
        "prime": P,
        "pool_size": K,
        "length": M,
        "directions": directions,
        "slopes": [[(a*direction[0] + d*direction[1]) % P for a, d in normals]
                   for direction in directions],
        "planted_coordinates": panel["planted_coordinates"],
        "jacobian_rank": jacobian_rank,
        "field_zeros": source_zeros,
        "directional": metrics,
        "full_hasse_s_pairs": 115,
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
