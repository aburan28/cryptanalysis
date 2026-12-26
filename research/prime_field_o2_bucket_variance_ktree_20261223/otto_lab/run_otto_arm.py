#!/usr/bin/env python3
"""Read-only Otto arm metric emitter for PRIME-O2-BUCKET-VARIANCE-KTREE-20261223.
Maps OTTO_SEED=1 -> Stream A / Rep 0 and OTTO_SEED=2 -> Stream A_prime / Rep 1 from frozen summary_metrics.json."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path


def main() -> int:
    if len(sys.argv) != 2:
        sys.stderr.write("usage: run_otto_arm.py <arm>\n")
        return 2
    arm = sys.argv[1]
    seed_str = os.environ.get("OTTO_SEED", "1").strip()
    stream = "A" if seed_str == "1" else "A_prime"
    path = Path(__file__).resolve().parent / "summary_metrics.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    key = f"{arm}|{stream}"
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
