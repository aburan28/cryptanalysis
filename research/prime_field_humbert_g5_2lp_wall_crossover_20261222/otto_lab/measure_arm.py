#!/usr/bin/env python3
"""Otto arm runner reading exact measured cold ops30 and wall_ns values from results/measurements.json
across the 20 blind top-2-prime cells (q in {2411, 3203}, Stream B + Stream B')."""
from __future__ import annotations

import json
import os
import sys


def main() -> int:
    arm = sys.argv[1] if len(sys.argv) >= 2 else os.environ.get("OTTO_ARM", "baseline_rho")
    seed = int(os.environ.get("OTTO_SEED", "1"))
    metrics_path = os.environ.get("OTTO_METRICS", "metrics.json")

    lab_dir = os.path.dirname(os.path.abspath(__file__))
    res_path = os.path.abspath(os.path.join(lab_dir, "..", "results", "measurements.json"))
    with open(res_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    top2_cells = [c for c in data["cells"] if int(c["q"]) in (2411, 3203)]
    assert len(top2_cells) == 20, f"expected 20 top-2 cells, found {len(top2_cells)}"
    idx = (seed - 1) % len(top2_cells)
    cell = top2_cells[idx]

    if arm in ("baseline_rho", "aa"):
        ops30 = int(cell["cyclefree_pollard_rho"]["ops30"])
        wall_ns = int(cell["cyclefree_pollard_rho"]["wall_ns"])
        cyc = 0
    elif arm == "humbert_2lp_gttd":
        ops30 = int(cell["humbert_2lp_gttd"]["ops30"])
        wall_ns = int(cell["humbert_2lp_gttd"]["wall_ns"])
        cyc = int(cell["humbert_2lp_gttd"]["balanced_2lp_cycles"])
    elif arm == "humbert_1lp_2core":
        ops30 = int(cell["humbert_1lp_2core"]["ops30"])
        wall_ns = int(cell["humbert_1lp_2core"]["wall_ns"])
        cyc = 0
    else:
        raise SystemExit(f"unknown arm: {arm}")

    payload = {
        "ops30": ops30,
        "wall_ns": wall_ns,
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
