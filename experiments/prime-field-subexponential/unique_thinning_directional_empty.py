#!/usr/bin/env python3
"""Frozen empty-target control for one/four directional Hasse systems."""

from itertools import combinations
import hashlib
import json
from pathlib import Path
import sys

from sympy import Poly, symbols

from toy_jacobian import GenusTwo
import unique_thinning_elimination as prior
import unique_thinning_directional as positive


PANEL = Path(__file__).with_name("unique_thinning_elimination.json")
PANEL_SHA256 = "6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f"
POSITIVE_SHA256 = "a3b916eb8b172e5d4a57d908f73d8b700ebe621a69602ecceed94f90bf7487dc"
PROTOCOL = "unique_thinning_directional_empty_protocol.md"


def marker(stage):
    print(stage, file=sys.stderr, flush=True)


def main():
    assert len(sys.argv) == 2 and sys.argv[1] in ("single", "four")
    arm = sys.argv[1]
    assert hashlib.sha256(PANEL.read_bytes()).hexdigest() == PANEL_SHA256
    assert hashlib.sha256(Path(positive.__file__).read_bytes()).hexdigest() == POSITIVE_SHA256
    panel = json.loads(PANEL.read_bytes())
    assert (panel["prime"], panel["length"], len(panel["points"])) == (31, 4, 9)
    points = tuple(tuple(point) for point in panel["points"])
    curve = GenusTwo(31)
    subset_sums = {prior.point_sum(curve, indices, points)
                   for indices in combinations(range(9), 4)}
    p0 = curve.point_divisor(*points[0])
    target = tuple(tuple(part) for part in panel["negative_target"])
    selected = None
    for k in range(1, 31):
        target = curve.add(target, p0)
        u, v = target
        if (len(u) == 3
                and all(curve.poly.evaluate(u, x) % 31 for x, _ in points)
                and curve.neg(target) not in subset_sums):
            selected = k
            break
    assert selected is not None, "no regular empty target in frozen scan"
    marker("empty-target-selected")

    b, c = symbols("b c")
    forms = [Poly(b * (y - curve.poly.evaluate(v, x))
                  - curve.poly.evaluate(u, x) * (c + x),
                  b, c, modulus=31) for x, y in points]
    assert all(form != 0 for form in forms)
    normals = [(int(form.coeff_monomial(b)) % 31,
                int(form.coeff_monomial(c)) % 31) for form in forms]
    valid = [(1, t) for t in range(31)
             if all((a + d*t) % 31 for a, d in normals if a or d)]
    assert len(valid) >= 4
    directions = valid[:1 if arm == "single" else 4]
    equations = [poly for direction in directions
                 for poly in positive.directional_coefficients(forms, (b, c), direction)]
    zeros = prior.grid_zero_set(equations, (b, c))
    assert zeros == [], "empty target has regular-chart source zero"
    marker("equations-and-grid-verified")

    basis, metrics = prior.measured_basis(equations, (b, c))
    marker("directional-basis-computed")
    assert prior.grid_zero_set(basis.polys, (b, c)) == zeros
    marker("basis-and-target-verified")
    print(json.dumps({
        "protocol": PROTOCOL,
        "arm": arm,
        "panel_sha256": PANEL_SHA256,
        "positive_source_sha256": POSITIVE_SHA256,
        "prime": 31,
        "pool_size": 9,
        "length": 4,
        "selected_shift": selected,
        "target": target,
        "four_subset_count": 126,
        "distinct_subset_sums": len(subset_sums),
        "directions": directions,
        "field_zeros": zeros,
        "directional": metrics,
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
