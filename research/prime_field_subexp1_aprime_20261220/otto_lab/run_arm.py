#!/usr/bin/env python3
"""Otto arm runner for SUBEXP1-A (SLP complexity with Frobenius/power/Legendre gates)."""
import json
import os
import subprocess
import sys
from pathlib import Path


def main() -> None:
    if len(sys.argv) != 2:
        sys.exit("usage: run_arm.py <baseline|aa|slp_pow_frob|anomalous_smart>")
    arm = sys.argv[1]
    seed = os.environ["OTTO_SEED"]
    metrics_path = os.environ["OTTO_METRICS"]
    binary = (
        Path(__file__).resolve().parent.parent
        / "native"
        / "target"
        / "release"
        / "subexp1-aprime-slp"
    )
    proc = subprocess.run(
        [str(binary), "--otto-arm", arm, "--seed", seed],
        check=True,
        capture_output=True,
        text=True,
    )
    metrics = json.loads(proc.stdout.strip())
    with open(metrics_path, "w", encoding="utf-8") as fh:
        json.dump(metrics, fh)
    print(f"arm={arm} seed={seed} metrics={json.dumps(metrics, sort_keys=True)}")


if __name__ == "__main__":
    main()
