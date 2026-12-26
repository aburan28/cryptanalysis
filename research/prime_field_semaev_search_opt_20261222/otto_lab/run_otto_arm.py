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
    arm = sys.argv[1]
    curve = sys.argv[2] if len(sys.argv) > 2 else "p16777259"
    stream = sys.argv[3] if len(sys.argv) > 3 else "A"
    sub = [
        r for r in ROWS
        if r["stream"] == stream
        and r["arm"] == arm
        and r["curve_id"] == curve
    ]
    if not sub:
        raise SystemExit(f"no rows for arm={arm} curve={curve} stream={stream}")
    metrics = {
        "n": len(sub),
        "verified": sum(1 for r in sub if r["verified"]),
        "mean_tb_ns": int(round(statistics.mean(r["tb_ns"] for r in sub))),
        "mean_search_ns": int(round(statistics.mean(r["search_ns"] for r in sub))),
        "mean_la_ns": int(round(statistics.mean(r["la_ns"] for r in sub))),
        "mean_total_ns": int(round(statistics.mean(r["total_ns"] for r in sub))),
        "mean_tb_ops30": int(round(statistics.mean(r["tb_ops30"] for r in sub))),
        "mean_search_ops30": int(round(statistics.mean(r["search_ops30"] for r in sub))),
        "mean_total_ops30": int(round(statistics.mean(r["total_ops30"] for r in sub))),
    }
    payload = json.dumps(metrics, sort_keys=True) + "\n"
    out_file = os.environ.get("OTTO_METRICS")
    if out_file:
        Path(out_file).write_text(payload, encoding="utf-8")
    print(payload, end="")


if __name__ == "__main__":
    main()
