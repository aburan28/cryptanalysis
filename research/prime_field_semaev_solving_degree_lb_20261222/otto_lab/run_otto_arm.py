#!/usr/bin/env python3
"""Read-only Otto arm metric emitter for SEMAEV-SOLVING-DEGREE-LB-20261222."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path


def main() -> int:
    if len(sys.argv) != 3:
        sys.stderr.write("usage: run_otto_arm.py <arm> <m>\n")
        return 2
    arm, m_str = sys.argv[1], sys.argv[2]
    path = Path(__file__).resolve().parent / "summary_metrics.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    key = f"{arm}|m{m_str}"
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
