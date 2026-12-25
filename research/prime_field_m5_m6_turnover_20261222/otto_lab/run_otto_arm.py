#!/usr/bin/env python3
"""Deterministic Otto arm runner reading precomputed metrics from results/measurements.json."""

import json
import os
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = json.loads((ROOT / "results" / "measurements.json").read_text(encoding="utf-8"))
ROWS = DATA["rows"]


def main() -> None:
    solver = sys.argv[1]
    m = int(sys.argv[2])
    curve = sys.argv[3] if len(sys.argv) > 3 else "p16777259"
    sub = [
        r for r in ROWS
        if r["stream"] == "A"
        and r["solver"] == solver
        and r["m"] == m
        and r["curve_id"] == curve
    ]
    if not sub:
        raise SystemExit(f"no rows for {solver} m={m} curve={curve}")
    metrics = {
        "n": len(sub),
        "verified": sum(1 for r in sub if r["verified"]),
        "mean_ops10": int(round(statistics.mean(r["total_ops10"] for r in sub))),
        "mean_ops30": int(round(statistics.mean(r["total_ops30"] for r in sub))),
        "mean_tb_ops30": int(round(statistics.mean(r["tb_ops30"] for r in sub))),
        "mean_wall_us": int(round(statistics.mean(r["total_wall_ns"] for r in sub) / 1000.0)),
    }
    payload = json.dumps(metrics, sort_keys=True) + "\n"
    out_file = os.environ.get("OTTO_METRICS")
    if out_file:
        Path(out_file).write_text(payload, encoding="utf-8")
    print(payload, end="")


if __name__ == "__main__":
    main()
