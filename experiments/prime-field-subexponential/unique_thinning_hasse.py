#!/usr/bin/env python3
"""Frozen truncated-Taylor Hasse-multiplicity control."""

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
PROTOCOL = "unique_thinning_hasse_protocol.md"


def marker(stage):
    print(stage, file=sys.stderr, flush=True)


def hasse_equations(forms, variables):
    b, c = variables
    indices = tuple((a, total-a) for total in range(M) for a in range(total + 1))
    zero = Poly(0, b, c, modulus=P)
    one = Poly(1, b, c, modulus=P)
    coeffs = {(0, 0): one}
    for form in forms:
        a = int(form.coeff_monomial(b)) % P
        d = int(form.coeff_monomial(c)) % P
        next_coeffs = {}
        for i, j in indices:
            value = form * coeffs.get((i, j), zero)
            if i:
                value += coeffs.get((i-1, j), zero) * a
            if j:
                value += coeffs.get((i, j-1), zero) * d
            next_coeffs[i, j] = value
        coeffs = next_coeffs
    return indices, [coeffs[index] for index in indices]


def main():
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
    indices, equations = hasse_equations(forms, (b, c))
    assert len(equations) == 10
    planted = {b: 6, c: 10}
    assert all(poly.eval(planted) % P == 0 for poly in equations)
    rows = [[int(poly.diff(variable).eval(planted)) % P for variable in (b, c)]
            for (index, poly) in zip(indices, equations, strict=True)
            if sum(index) == M-1]
    jacobian_rank = 2 - kernel_vector(rows, P)[0]
    assert jacobian_rank == 2
    grid_zeros = prior.grid_zero_set(equations, (b, c))
    assert grid_zeros == [(6, 10)]
    marker("equations-and-grid-verified")

    basis, metrics = prior.measured_basis(equations, (b, c))
    marker("hasse-basis-computed")
    basis_zeros = prior.grid_zero_set(basis.polys, (b, c))
    assert basis_zeros == grid_zeros
    assert all(poly.total_degree() <= 1 for poly in basis.polys)
    basis_rows = [[int(poly.coeff_monomial(variable)) % P for variable in (b, c)]
                  for poly in basis.polys]
    basis_rank = 2 - kernel_vector(basis_rows, P)[0]
    assert basis_rank == 2
    assert prior.point_sum(curve, panel["planted_indices"], points) == curve.neg(target)
    marker("basis-and-target-verified")

    print(json.dumps({
        "protocol": PROTOCOL,
        "panel_sha256": PANEL_SHA256,
        "prime": P,
        "pool_size": K,
        "length": M,
        "hasse_multiindices": indices,
        "planted_coordinates": panel["planted_coordinates"],
        "hasse_top_jacobian_rank": jacobian_rank,
        "field_zeros": grid_zeros,
        "basis_linear_rank": basis_rank,
        "hasse": metrics,
        "signed_baseline_s_pairs": panel["signed"]["s_pairs"],
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
