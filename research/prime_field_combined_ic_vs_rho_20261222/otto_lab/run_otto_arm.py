#!/usr/bin/env python3
"""Deterministic Otto arm runner reading precomputed metrics from results_raw.json."""

import json
import os
import statistics
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
ROWS = json.loads((BASE / "results_raw.json").read_text(encoding="utf-8"))


def main():
    arm = sys.argv[1]
    curve = sys.argv[2] if len(sys.argv) > 2 else "p1048583"
    sub = [r for r in ROWS if r["arm"] == arm and r["curve_id"] == curve]
    if not sub:
        raise SystemExit(f"no rows for arm={arm} curve={curve}")
    metrics = {
        "n": len(sub),
        "verified": sum(1 for r in sub if r["verified"]),
        "mean_ops10": int(round(statistics.mean(r["ops10"] for r in sub))),
        "mean_ops30": int(round(statistics.mean(r["ops30"] for r in sub))),
        "mean_wall_us": int(round(statistics.mean(r["wall_ms"] for r in sub) * 1000.0)),
        "mean_trials_or_steps": int(round(statistics.mean(r["trials_or_steps"] for r in sub))),
    }
    payload = json.dumps(metrics, sort_keys=True) + "\n"
    out_file = os.environ.get("OTTO_METRICS")
    if out_file:
        Path(out_file).write_text(payload, encoding="utf-8")
    print(payload, end="")


if __name__ == "__main__":
    main()
