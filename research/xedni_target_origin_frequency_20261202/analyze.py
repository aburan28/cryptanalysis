#!/usr/bin/env python3
"""Frozen paired analysis for the target-origin Xedni recovery panel."""

from __future__ import annotations

from collections import Counter, defaultdict
import json
from pathlib import Path
import sys


def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: analyze.py ROWS.jsonl SUMMARY.json")
    source, destination = map(Path, sys.argv[1:])
    rows = [json.loads(line) for line in source.read_text().splitlines() if line.strip()]
    expected = 1600
    status = Counter(row["status"] for row in rows)
    fields = (
        "scheduled", "ok", "baseline_success", "origin_success",
        "baseline_recovered", "origin_recovered", "baseline_channel",
        "origin_channel", "origin_only", "baseline_only", "both", "neither",
        "origin_degenerate", "origin_construction_error",
        "baseline_checks", "origin_checks",
    )
    by_r = defaultdict(lambda: Counter({field: 0 for field in fields}))
    by_cell = defaultdict(lambda: Counter({field: 0 for field in fields}))
    internal_failures = []
    for row_number, row in enumerate(rows, 1):
        key = f"p={row['p']}/family={row['family']}/lift={row['lift']}/r={row['r']}"
        for bucket in (by_r[str(row["r"])], by_cell[key]):
            bucket["scheduled"] += 1
            if row["status"] != "ok":
                continue
            bucket["ok"] += 1
            baseline_recovered = row.get("dl_recovered", 0)
            origin_recovered = row.get("origin_dl_recovered", 0)
            bucket["baseline_success"] += row.get("success", 0)
            bucket["origin_success"] += row.get("origin_success", 0)
            bucket["baseline_recovered"] += baseline_recovered
            bucket["origin_recovered"] += origin_recovered
            bucket["baseline_channel"] += row.get("baseline_channel", 0)
            bucket["origin_channel"] += row.get("origin_channel", 0)
            bucket["origin_degenerate"] += row.get("origin_degenerate", 0)
            bucket["origin_construction_error"] += row.get("origin_construction_error", 0)
            bucket["baseline_checks"] += row.get("baseline_checks", 0)
            bucket["origin_checks"] += row.get("origin_checks", 0)
            if baseline_recovered and origin_recovered:
                bucket["both"] += 1
            elif origin_recovered:
                bucket["origin_only"] += 1
            elif baseline_recovered:
                bucket["baseline_only"] += 1
            else:
                bucket["neither"] += 1
            if row.get("origin_dl_recovered", 0) and not row.get("origin_channel", 0):
                internal_failures.append(row_number)
    summary = {
        "schema_version": 1,
        "expected_rows": expected,
        "observed_rows": len(rows),
        "complete": len(rows) == expected,
        "status_counts": dict(sorted(status.items())),
        "internal_failures": internal_failures,
        "by_r": {key: dict(value) for key, value in sorted(by_r.items())},
        "by_cell": {key: dict(value) for key, value in sorted(by_cell.items())},
    }
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
