#!/usr/bin/env python3
"""Helper invoked by Otto to emit integer metrics JSON for a named arm from measurements.json."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "measurements.json").read_text(encoding="utf-8"))
ARM = sys.argv[1]
CURVE = sys.argv[2] if len(sys.argv) > 2 else "p16777259"
K = int(sys.argv[3]) if len(sys.argv) > 3 else 64
STREAM = sys.argv[4] if len(sys.argv) > 4 else "A"

matches = [
    r for r in DATA["rows"]
    if r["arm"] == ARM and r["curve"] == CURVE and r["k"] == K and r["stream"] == STREAM
]
assert len(matches) == 1, f"expected 1 row for arm={ARM} curve={CURVE} k={K} stream={STREAM}, got {len(matches)}"
row = matches[0]

metrics = {
    "setup_ns": int(row["setup_ns"]),
    "query_ns": int(row["query_ns"]),
    "total_ns": int(row["total_ns"]),
    "setup_ops30": int(row["setup_ops30"]),
    "query_ops30": int(row["query_ops30"]),
    "total_ops30": int(row["total_ops30"]),
    "table_bytes_est": int(row["table_bytes_est"]),
    "verified": int(row["verified"]),
    "total_targets": int(row["total_targets"]),
}
payload = json.dumps(metrics, sort_keys=True)
if "OTTO_METRICS" in os.environ:
    Path(os.environ["OTTO_METRICS"]).write_text(payload + "\n", encoding="utf-8")
print(payload)
