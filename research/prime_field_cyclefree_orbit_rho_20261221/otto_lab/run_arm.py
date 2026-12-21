#!/usr/bin/env python3
"""Pinned Otto runner wrapper for CYCLEFREE-AUT-ORBIT-RHO-20261221."""
import json
import os
import subprocess
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parent.parent / "native" / "target" / "release" / "orbit-rho"


def main() -> None:
    if len(sys.argv) < 2:
        raise SystemExit("usage: run_arm.py <arm>")
    arm = sys.argv[1]
    seed = os.environ["OTTO_SEED"]
    res = subprocess.run(
        [str(BIN), "--mode", "otto", "--arm", arm, "--seed", seed],
        check=True,
        capture_output=True,
        text=True,
    )
    metrics = json.loads(res.stdout.strip())
    with open(os.environ["OTTO_METRICS"], "w") as fh:
        json.dump(metrics, fh)
    print(f"arm={arm} seed={seed} {res.stdout.strip()}")


if __name__ == "__main__":
    main()
