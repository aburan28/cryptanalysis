#!/usr/bin/env python3
"""Helper invoked by `otto ab` so Otto records JSON metrics with OTTO_SEED."""
import json
import subprocess
import sys
from pathlib import Path

def main():
    if len(sys.argv) < 5:
        print("usage: run_otto_arm.py <curve> <method> <w> <n_solves>", file=sys.stderr)
        raise SystemExit(2)
    curve, method, w, n_solves = sys.argv[1:5]
    here = Path(__file__).resolve().parent
    bin_path = here / "native" / "target" / "release" / "rho-tagtrace-bench"
    proc = subprocess.run(
        [str(bin_path), "--single", curve, method, w, n_solves],
        capture_output=True,
        text=True,
        check=True,
    )
    row = json.loads(proc.stdout.strip())
    # Emit compact JSON metric object for otto ab
    print(json.dumps({
        "ops30_per_solve": row["ops30_per_solve"],
        "ops10_per_solve": row["ops10_per_solve"],
        "ns_per_solve": row["ns_per_solve"],
        "ns_per_step": row["ns_per_step"],
        "steps_per_solve": row["steps_per_solve"],
        "recovered": row["recovered"],
        "n_solves": row["n_solves"],
    }))

if __name__ == "__main__":
    main()
