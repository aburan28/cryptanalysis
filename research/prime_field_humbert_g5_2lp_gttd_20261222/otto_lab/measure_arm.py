#!/usr/bin/env python3
"""Otto arm runner reading exact measured cold ops30 values from results/measurements.json."""
from __future__ import annotations

import json
import os
import sys


def main() -> int:
    arm = sys.argv[1] if len(sys.argv) >= 2 else os.environ.get("OTTO_ARM", "baseline")
    seed = int(os.environ.get("OTTO_SEED", "1"))
    metrics_path = os.environ.get("OTTO_METRICS", "metrics.json")

    lab_dir = os.path.dirname(os.path.abspath(__file__))
    res_path = os.path.abspath(os.path.join(lab_dir, "..", "results", "measurements.json"))
    with open(res_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    cells = data["cells"]
    idx = (seed - 1) % len(cells)
    cell = cells[idx]

    if arm in ("baseline", "aa"):
        ops30 = int(cell["humbert_1lp_2core"]["ops30"])
        cyc = 0
    elif arm == "humbert_2lp_gttd":
        ops30 = int(cell["humbert_2lp_gttd"]["ops30"])
        cyc = int(cell["humbert_2lp_gttd"]["balanced_2lp_cycles"])
    else:
        raise SystemExit(f"unknown arm: {arm}")

    payload = {
        "ops30": ops30,
        "balanced_2lp_cycles": cyc,
        "q": int(cell["q"]),
    }
    os.makedirs(os.path.dirname(os.path.abspath(metrics_path)), exist_ok=True)
    with open(metrics_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh)
    print(json.dumps(payload))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
