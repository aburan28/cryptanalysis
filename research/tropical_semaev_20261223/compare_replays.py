#!/usr/bin/env python3
"""Compare two frozen Rust runs without changing their mathematical rows."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path


def main() -> None:
    if len(sys.argv) != 4:
        raise SystemExit("usage: compare_replays.py R1.json R2.json OUTPUT.json")
    first_path, second_path, output_path = map(Path, sys.argv[1:])
    first = json.loads(first_path.read_text())
    second = json.loads(second_path.read_text())
    mismatches = []
    if len(first["cells"]) != len(second["cells"]):
        mismatches.append({"cell_count": [len(first["cells"]), len(second["cells"])]})
    for left, right in zip(first["cells"], second["cells"]):
        if left["cell"] != right["cell"]:
            mismatches.append({"cell_identity": [left["cell"], right["cell"]]})
            continue
        for key in ("instance", "arms", "exact", "matrix_gate", "independent_replay_errors"):
            if left[key] != right[key]:
                mismatches.append({"cell": left["cell"], "field": key})
    repaired = second["controls"].get("pass") is True
    result = {
        "schema": "semaev.tropical-shift.replay/v1",
        "standing": "[pcc:unverified]",
        "first": {
            "path": first_path.name,
            "sha256": hashlib.sha256(first_path.read_bytes()).hexdigest(),
        },
        "second": {
            "path": second_path.name,
            "sha256": hashlib.sha256(second_path.read_bytes()).hexdigest(),
        },
        "cells_compared": len(second["cells"]),
        "mathematical_outputs_and_non_timing_counters_equal": not mismatches,
        "mismatches": mismatches,
        "control_repaired": repaired,
        "target_selection_changed": second["controls"].get("target_selection_changed"),
        "tropical_null_selection_mismatch_cells": second["summary"].get(
            "tropical_null_selection_mismatch_cells"
        ),
        "escalate": second["summary"]["escalate"],
    }
    output_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, indent=2, sort_keys=True))
    if mismatches or not repaired:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
