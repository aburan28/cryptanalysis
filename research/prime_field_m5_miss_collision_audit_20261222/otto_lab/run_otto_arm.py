#!/usr/bin/env python3
"""Helper invoked by Otto to emit integer metrics JSON for a named arm from measurements.json."""
from __future__ import annotations

import json
import os
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "measurements.json").read_text(encoding="utf-8"))
ARM = sys.argv[1]
BITS = int(sys.argv[2]) if len(sys.argv) > 2 else 28
STREAM = sys.argv[3] if len(sys.argv) > 3 else "A"

rows = [
    r for r in DATA["rows"]
    if r["arm"] == ARM and r["bits"] == BITS and r["stream"] == STREAM
]
assert rows, f"no rows for arm={ARM} bits={BITS} stream={STREAM}"
mh_sum = sum(r["miss_hits"] for r in rows)
th_sum = sum(r["table_hits"] for r in rows)
rel_sum = mh_sum + th_sum

metrics = {
    "mean_tb_ns": int(round(statistics.mean(r["tb_ns"] for r in rows))),
    "mean_search_ns": int(round(statistics.mean(r["search_ns"] for r in rows))),
    "mean_la_ns": int(round(statistics.mean(r["la_ns"] for r in rows))),
    "mean_total_ns": int(round(statistics.mean(r["total_ns"] for r in rows))),
    "mean_total_ops30": int(round(statistics.mean(r["total_ops30"] for r in rows))),
    "miss_hits_sum": int(mh_sum),
    "table_hits_sum": int(th_sum),
    "miss_frac_ppm": int(round(1_000_000 * mh_sum / rel_sum)) if rel_sum else 0,
    "memory_bytes": int(rows[0]["table_bytes_est"]),
    "n": len(rows),
    "verified": sum(1 for r in rows if r["verified"]),
}
payload = json.dumps(metrics, sort_keys=True)
if "OTTO_METRICS" in os.environ:
    Path(os.environ["OTTO_METRICS"]).write_text(payload + "\n", encoding="utf-8")
print(payload)
