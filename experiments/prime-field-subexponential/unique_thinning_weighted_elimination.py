#!/usr/bin/env python3
"""Frozen Buchberger comparison for weighted zero-slot equations."""

import hashlib
import json
from pathlib import Path
import sys

from sympy import Poly

from toy_jacobian import GenusTwo
import unique_thinning_elimination as prior


P = 31
M = 4
K = 9
PANEL = Path(__file__).with_name("unique_thinning_elimination.json")
PANEL_SHA256 = "6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f"
PROTOCOL = "unique_thinning_weighted_elimination_protocol.md"


def marker(stage):
    print(stage, file=sys.stderr, flush=True)


def weighted_equations(variables, coeffs, points):
    b, c = variables
    zero = Poly(0, b, c, modulus=P)
    one = Poly(1, b, c, modulus=P)
    values = []
    for x, _ in points:
        value = one * pow(x, M, P)
        for degree, coefficient in enumerate(coeffs):
            value += coefficient * pow(x, degree, P)
        values.append(value)
    equations = []
    for r in range(M):
        product = [one] + [zero] * (M - 1)
        for i, value in enumerate(values):
            weighted = value * pow(i + 1, r, P)
            product = [
                product[degree] * weighted
                + (product[degree - 1] if degree else zero)
                for degree in range(M)
            ]
        equations.extend(product)
    return equations


def main():
    raw = PANEL.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == PANEL_SHA256
    panel = json.loads(raw)
    assert (panel["prime"], panel["length"], len(panel["points"])) == (P, M, K)
    points = tuple(tuple(point) for point in panel["points"])
    target = tuple(tuple(part) for part in panel["negative_target"])
    planted = tuple(panel["planted_coordinates"])
    assert planted == (6, 10)
    marker("panel-loaded")

    curve = GenusTwo(P)
    variables, coeffs, _, unsigned, _ = prior.system(curve, points, target)
    weighted = weighted_equations(variables, coeffs, points)
    assert len(weighted) == M * M
    assignment = dict(zip(variables, planted, strict=True))
    assert all(poly.eval(assignment) % P == 0 for poly in weighted)
    marker("equations-built")

    basis, metrics = prior.measured_basis(weighted, variables)
    marker("weighted-basis-computed")
    baseline_zeros = [tuple(pair) for pair in panel["unsigned_field_zeros"]]
    unsigned_zeros = prior.grid_zero_set(unsigned, variables)
    weighted_zeros = prior.grid_zero_set(weighted, variables)
    basis_zeros = prior.grid_zero_set(basis.polys, variables)
    assert unsigned_zeros == baseline_zeros
    assert weighted_zeros == baseline_zeros
    assert basis_zeros == baseline_zeros
    marker("grid-verified")

    print(json.dumps({
        "protocol": PROTOCOL,
        "panel_sha256": PANEL_SHA256,
        "prime": P,
        "length": M,
        "pool_size": K,
        "planted_coordinates": planted,
        "weighted": metrics,
        "unsigned_baseline_s_pairs": panel["unsigned"]["s_pairs"],
        "unsigned_baseline_max_raw_s_degree": panel["unsigned"]["max_raw_s_degree"],
        "unsigned_baseline_max_raw_s_terms": panel["unsigned"]["max_raw_s_terms"],
        "weighted_field_zeros": weighted_zeros,
        "baseline_field_zeros": baseline_zeros,
        "s_pair_hypothesis_passed": metrics["s_pairs"] < panel["unsigned"]["s_pairs"],
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
