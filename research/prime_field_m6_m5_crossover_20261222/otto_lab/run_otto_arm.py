#!/usr/bin/env python3
"""Read-only Otto arm emitter for M6-4-2-VS-M5-3-2-CROSSOVER-20261222."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path


def main() -> int:
    if len(sys.argv) != 4:
        sys.stderr.write("usage: run_otto_arm.py <arm> <curve_id> <stream>\n")
        return 2
    arm, curve_id, stream = sys.argv[1], sys.argv[2], sys.argv[3]
    path = Path(__file__).resolve().parent / "measurements.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    rows = [
        r for r in data["rows"]
        if r["arm"] == arm and r["curve_id"] == curve_id and r["stream"] == stream
    ]
    if not rows:
        sys.stderr.write(f"no rows for {arm} {curve_id} {stream}\n")
        return 1
    n = len(rows)
    out = {
        "n": n,
        "verified": sum(1 for r in rows if r["verified"]),
        "mean_tb_ns": round(sum(r["tb_ns"] for r in rows) / n),
        "mean_search_ns": round(sum(r["search_ns"] for r in rows) / n),
        "mean_la_ns": round(sum(r["la_ns"] for r in rows) / n),
        "mean_total_ns": round(sum(r["total_ns"] for r in rows) / n),
        "mean_total_ops30": round(sum(r["total_ops30"] for r in rows) / n),
        "mean_table_bytes": round(sum(r["table_bytes_est"] for r in rows) / n),
    }
    payload = json.dumps(out, sort_keys=True) + "\n"
    out_file = os.environ.get("OTTO_METRICS")
    if out_file:
        Path(out_file).write_text(payload, encoding="utf-8")
    print(payload, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
