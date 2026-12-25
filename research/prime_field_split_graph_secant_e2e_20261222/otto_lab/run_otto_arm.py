#!/usr/bin/env python3
"""Read-only Otto arm metric emitter for SPLIT-GRAPH-SECANT-E2E-20261222."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path


def main() -> int:
    if len(sys.argv) != 5:
        sys.stderr.write("usage: run_otto_arm.py <arm> <p> <d> <stream>\n")
        return 2
    arm, p_str, d_str, stream = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
    path = Path(__file__).resolve().parent / "summary_metrics.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    key = f"{arm}|{p_str}|{d_str}|{stream}"
    if key not in data["cells"]:
        sys.stderr.write(f"missing key {key}\n")
        return 1
    out = data["cells"][key]
    payload = json.dumps(out, sort_keys=True) + "\n"
    out_file = os.environ.get("OTTO_METRICS")
    if out_file:
        Path(out_file).write_text(payload, encoding="utf-8")
    print(payload, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
