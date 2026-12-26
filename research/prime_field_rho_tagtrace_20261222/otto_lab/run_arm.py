#!/usr/bin/env python3
import json
import os
import subprocess
import sys
from pathlib import Path

def main():
    curve, method, w, n_solves = sys.argv[1:5]
    bin_path = Path(__file__).resolve().parent.parent / "native" / "target" / "release" / "rho-tagtrace-bench"
    proc = subprocess.run(
        [str(bin_path), "--single", curve, method, w, n_solves],
        capture_output=True,
        text=True,
        check=True,
    )
    row = json.loads(proc.stdout.strip())
    payload = {
        "ops30_total": int(row["ops30_total"]),
        "ops10_total": int(row["ops10_total"]),
        "steps": int(row["steps"]),
        "recovered": int(row["recovered"]),
        "n_solves": int(row["n_solves"]),
        "ns_total": int(row["ns_total"]),
    }
    out_path = os.environ.get("OTTO_METRICS")
    if out_path:
        Path(out_path).write_text(json.dumps(payload, indent=2) + "\n")
    print(json.dumps(payload))

if __name__ == "__main__":
    main()
