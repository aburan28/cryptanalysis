#!/usr/bin/env python3
"""Frozen tangent check for Vandermonde-reweighted norm-root slots."""

import hashlib
import json
from pathlib import Path

from toy_jacobian import GenusTwo


P = 31
M = 5
K = 11
PANEL_SHA256 = "ecca70e2679df3a4eeecac39a3f5eb70f31cca09ce28aa23b7e1f9f1260cc9af"
PANEL = Path(__file__).with_name("unique_thinning_m5.json")
PROTOCOL = "unique_thinning_weighted_tangent_protocol.md"


def rank_mod(rows, modulus):
    work = [[value % modulus for value in row] for row in rows]
    if not work:
        return 0
    rank = 0
    for column in range(len(work[0])):
        pivot = next((i for i in range(rank, len(work)) if work[i][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        inverse = pow(work[rank][column], -1, modulus)
        work[rank] = [value * inverse % modulus for value in work[rank]]
        for i in range(len(work)):
            if i == rank or not work[i][column]:
                continue
            scale = work[i][column]
            work[i] = [
                (left - scale * right) % modulus
                for left, right in zip(work[i], work[rank], strict=True)
            ]
        rank += 1
    return rank


def truncated_product(values, gradients, weights):
    coeffs = [0] * M
    derivatives = [[0, 0, 0] for _ in range(M)]
    coeffs[0] = 1
    for value, gradient, weight in zip(values, gradients, weights, strict=True):
        new_coeffs = [0] * M
        new_derivatives = [[0, 0, 0] for _ in range(M)]
        for degree in range(M):
            new_coeffs[degree] = (
                weight * value * coeffs[degree]
                + (coeffs[degree - 1] if degree else 0)
            ) % P
            for coordinate in range(3):
                new_derivatives[degree][coordinate] = (
                    weight * gradient[coordinate] * coeffs[degree]
                    + weight * value * derivatives[degree][coordinate]
                    + (derivatives[degree - 1][coordinate] if degree else 0)
                ) % P
        coeffs, derivatives = new_coeffs, new_derivatives
    return coeffs, derivatives


def main():
    data_bytes = PANEL.read_bytes()
    assert hashlib.sha256(data_bytes).hexdigest() == PANEL_SHA256
    panel = json.loads(data_bytes)
    assert (panel["prime"], panel["length"], len(panel["points"])) == (P, M, K)
    points = [tuple(point) for point in panel["points"]]
    selected = tuple(panel["planted_indices"])
    assert selected == (0, 1, 2, 3, 4)
    b, c0, c1 = panel["planted_coordinates"]
    assert (b, c0, c1) == (13, 17, 22)
    target = tuple(tuple(part) for part in panel["negative_target"])
    curve = GenusTwo(P)
    poly = curve.poly
    u, v = target
    w = poly.exact_quotient(poly.sub(curve.coefficients, poly.mul(v, v)), u)

    values = []
    gradients = []
    for x, _ in points:
        ux, vx, wx = (poly.evaluate(item, x) % P for item in (u, v, w))
        h = (x + b) % P
        c = (c0 + c1 * x) % P
        value = (wx * h * h - 2 * vx * h * c - ux * c * c) % P
        dc = (-2 * vx * h - 2 * ux * c) % P
        gradient = ((2 * wx * h - 2 * vx * c) % P, dc, dc * x % P)
        values.append(value)
        gradients.append(gradient)
    zeros = tuple(i for i, value in enumerate(values) if value == 0)
    assert zeros == selected

    total = curve.identity
    for i in selected:
        total = curve.add(total, curve.point_divisor(*points[i]))
    assert curve.neg(total) == target

    rows = []
    unweighted_rank = None
    formula_matches = []
    for r in range(M):
        weights = [pow(i + 1, r, P) for i in range(K)]
        coeffs, derivatives = truncated_product(values, gradients, weights)
        assert all(value == 0 for value in coeffs)
        outside = 1
        for i in range(K):
            if i not in selected:
                outside = outside * weights[i] * values[i] % P
        expected = [
            outside * sum(weights[i] * gradients[i][coordinate] for i in selected) % P
            for coordinate in range(3)
        ]
        matches = expected == derivatives[M - 1]
        assert matches
        formula_matches.append(matches)
        if r == 0:
            unweighted_rank = rank_mod(derivatives, P)
        rows.extend(derivatives)
    weighted_rank = rank_mod(rows, P)
    assert unweighted_rank is not None and unweighted_rank <= 1
    assert weighted_rank == 3

    print(json.dumps({
        "protocol": PROTOCOL,
        "panel_sha256": PANEL_SHA256,
        "prime": P,
        "length": M,
        "pool_size": K,
        "planted_indices": selected,
        "planted_coordinates": [b, c0, c1],
        "norm_values": values,
        "unweighted_jacobian_rank": unweighted_rank,
        "weighted_jacobian_rank": weighted_rank,
        "top_derivative_formula_matches": formula_matches,
        "top_gradient_rows": [rows[r * M + M - 1] for r in range(M)],
        "target_replayed": True,
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
