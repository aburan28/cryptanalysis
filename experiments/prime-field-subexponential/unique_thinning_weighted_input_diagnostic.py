#!/usr/bin/env python3
"""Post-timeout input and grid diagnostic; never runs elimination."""

import hashlib
import json
from pathlib import Path

from toy_jacobian import GenusTwo
import unique_thinning_elimination as prior
from unique_thinning_weighted_elimination import weighted_equations


PANEL = Path(__file__).with_name("unique_thinning_elimination.json")
PANEL_SHA256 = "6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f"
PROTOCOL = "unique_thinning_weighted_input_diagnostic_protocol.md"


def metrics(equations):
    return {
        "input_equations": len(equations),
        "input_total_terms": sum(len(poly.terms()) for poly in equations),
        "input_max_total_degree": max(poly.total_degree() for poly in equations),
    }


def main():
    raw = PANEL.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == PANEL_SHA256
    panel = json.loads(raw)
    curve = GenusTwo(31)
    points = tuple(tuple(point) for point in panel["points"])
    target = tuple(tuple(part) for part in panel["negative_target"])
    variables, coeffs, _, unsigned, _ = prior.system(curve, points, target)
    weighted = weighted_equations(variables, coeffs, points)
    baseline = [tuple(pair) for pair in panel["unsigned_field_zeros"]]
    unsigned_zeros = prior.grid_zero_set(unsigned, variables)
    unweighted_zeros = prior.grid_zero_set(weighted[:4], variables)
    weighted_zeros = prior.grid_zero_set(weighted, variables)
    assert unsigned_zeros == baseline
    assert unweighted_zeros == baseline
    assert weighted_zeros == baseline
    print(json.dumps({
        "protocol": PROTOCOL,
        "panel_sha256": PANEL_SHA256,
        "prime": 31,
        "length": 4,
        "pool_size": 9,
        "baseline_unsigned_remainder": metrics(unsigned),
        "unweighted_symmetric": metrics(weighted[:4]),
        "vandermonde_weighted": metrics(weighted),
        "field_zero_set": weighted_zeros,
        "grid_points_checked": 30 * 31,
        "buchberger_run": False,
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
