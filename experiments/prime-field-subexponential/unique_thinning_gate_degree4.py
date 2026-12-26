#!/usr/bin/env python3
"""Frozen degree-four continuation of the balanced-gate control."""

import hashlib
import json
from pathlib import Path
import sys

from toy_jacobian import GenusTwo
import unique_thinning_gate_degree as prior


ROOT = Path(__file__).parent
SOURCE = ROOT / "unique_thinning_gate_degree.py"
SOURCE_SHA = "d8a78e4bc8c703c841e549a061908f8fdb221f6f462634863ae71fdba07d2cd1"
RECEIPTS = {
    "positive": (
        ROOT / "unique_thinning_gate_degree_positive.json",
        "22e8fcdd74434da3742db6d1225692b9365c5d5affa81958a1579e9cb129a17d",
    ),
    "empty": (
        ROOT / "unique_thinning_gate_degree_empty.json",
        "e72c6adc03ce3462b3c6923b70a54f1dbf1598633650b11406e50c30834b4495",
    ),
}


def main():
    assert len(sys.argv) == 2 and sys.argv[1] in RECEIPTS
    arm = sys.argv[1]
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_SHA
    for path, digest in prior.SHA.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    receipt_path, receipt_sha = RECEIPTS[arm]
    assert hashlib.sha256(receipt_path.read_bytes()).hexdigest() == receipt_sha
    receipt = json.loads(receipt_path.read_bytes())
    assert receipt["arm"] == arm
    assert receipt["variables"] == 30
    assert receipt["equations"] == 32
    assert receipt["macaulay"][-1]["degree"] == 3
    assert receipt["macaulay"][-1]["rank"] == 4496
    assert not receipt["macaulay"][-1]["unit_in_span"]
    prior.marker("frozen-degree-three-receipt-verified")

    panel = json.loads(prior.PANEL.read_bytes())
    previous = json.loads((prior.POSITIVE if arm == "positive" else prior.EMPTY).read_bytes())
    points = [tuple(point) for point in panel["points"]]
    target = panel["negative_target"] if arm == "positive" else previous["target"]
    names, equations, forms = prior.build_system(GenusTwo(prior.P), points, target)
    zeros = prior.verify_grid(
        names, equations, forms,
        [tuple(point) for point in previous["field_zeros"]],
    )
    assert len(names) == 30 and len(equations) == 32
    prior.marker("gate-system-and-grid-verified")

    result = prior.macaulay(equations, len(names), 4)
    prior.marker("degree-four-processed")
    if arm == "positive":
        assert not result["unit_in_span"]
    print(json.dumps({
        "protocol": "unique_thinning_gate_degree4_protocol.md",
        "arm": arm,
        "prime": prior.P,
        "pool_size": len(points),
        "length": prior.M,
        "direction": [1, 1],
        "source_sha256": SOURCE_SHA,
        "degree_three_receipt_sha256": receipt_sha,
        "gate_variables": len(names) - 2,
        "variables": len(names),
        "equations": len(equations),
        "equation_max_degree": max(map(prior.degree, equations)),
        "regular_grid_zeros": zeros,
        "support_cap": prior.SUPPORT_CAP,
        "macaulay": result,
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
