#!/usr/bin/env python3
"""Frozen empty-coloring control on the signed genus-two panel."""

import hashlib
import json
from pathlib import Path
import sys

from sympy import Poly

from toy_jacobian import GenusTwo
import unique_thinning_elimination as prior


P = 31
K = 9
M = 4
COLORS = (0, 1, 2, 3, 0, 1, 2, 3, 0)
PANEL = Path(__file__).with_name("unique_thinning_elimination.json")
PANEL_SHA256 = "6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f"
PROTOCOL = "unique_thinning_colored_empty_protocol.md"


def marker(stage):
    print(stage, file=sys.stderr, flush=True)


def main():
    raw = PANEL.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == PANEL_SHA256
    panel = json.loads(raw)
    assert (panel["prime"], panel["length"], len(panel["points"])) == (P, M, K)
    assert tuple(panel["planted_indices"]) == (0, 1, 2, 4)
    assert COLORS[0] == COLORS[4]
    points = tuple(tuple(point) for point in panel["points"])
    target = tuple(tuple(part) for part in panel["negative_target"])
    marker("panel-loaded")

    curve = GenusTwo(P)
    variables, _, _, _, _ = prior.system(curve, points, target)
    b, c = variables
    u, v = target
    one = Poly(1, b, c, modulus=P)
    equations = [one for _ in range(M)]
    for i, (x, y) in enumerate(points):
        evaluation = Poly(
            b * (y - curve.poly.evaluate(v, x))
            - curve.poly.evaluate(u, x) * (c + x),
            b, c, modulus=P,
        )
        equations[COLORS[i]] *= evaluation
    marker("equations-built")

    basis, metrics = prior.measured_basis(equations, variables)
    marker("empty-basis-computed")
    zeros = prior.grid_zero_set(equations, variables)
    basis_zeros = prior.grid_zero_set(basis.polys, variables)
    assert zeros == basis_zeros == []
    assert len(basis.polys) == 1 and basis.polys[0].total_degree() == 0
    marker("grid-verified")

    print(json.dumps({
        "protocol": PROTOCOL,
        "panel_sha256": PANEL_SHA256,
        "prime": P,
        "pool_size": K,
        "length": M,
        "colors": COLORS,
        "color_class_sizes": [COLORS.count(j) for j in range(M)],
        "planted_indices": panel["planted_indices"],
        "colored_empty": metrics,
        "field_zeros": zeros,
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
