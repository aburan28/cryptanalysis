#!/usr/bin/env python3
"""Otto arm runner for L2-STAIRCASE-SLOPE-20261221.

Invokes the compiled zero-dependency Rust binary in `--otto` mode for a single
(arm, seed) pair across the paired (p, m, t) Kummer/Semaev ladder cells.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

LAB_DIR = Path(__file__).resolve().parent
BIN = LAB_DIR.parent / "native" / "target" / "release" / "l2-tropical-staircase"

ALLOWED_ARMS = {
    "uniform",
    "pole",
    "reverse_tower",
    "best_searched",
    "uniform_aa",
    "ray_scale_3x_uniform",
}


def main() -> None:
    if len(sys.argv) != 2 or sys.argv[1] not in ALLOWED_ARMS:
        raise SystemExit(f"usage: run_arm.py <{'|'.join(sorted(ALLOWED_ARMS))}>")
    arm = sys.argv[1]
    seed = os.environ.get("OTTO_SEED", "0")
    res = subprocess.run(
        [str(BIN), "--otto", "--arm", arm, "--seed", str(seed)],
        check=True,
        capture_output=True,
        text=True,
    )
    payload = json.loads(res.stdout.strip())
    metrics = {k: int(v) for k, v in payload.items()}
    metrics_path = os.environ.get("OTTO_METRICS")
    if metrics_path:
        with open(metrics_path, "w", encoding="utf-8") as fh:
            json.dump(metrics, fh)
    print(json.dumps(metrics, sort_keys=True))


if __name__ == "__main__":
    main()
