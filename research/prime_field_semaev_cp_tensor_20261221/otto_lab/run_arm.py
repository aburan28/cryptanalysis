#!/usr/bin/env python3
"""Otto harness wrapper invoking the compiled SEMAEV-CP-TENSOR Rust binary for a single arm and seed."""
import json
import os
import subprocess
import sys
from pathlib import Path

LAB_DIR = Path(__file__).resolve().parent
BIN = LAB_DIR.parent / "native" / "target" / "release" / "semaev-cp-tensor"


def main() -> None:
    if len(sys.argv) < 2:
        raise SystemExit("usage: run_arm.py <arm>")
    arm = sys.argv[1]
    seed = os.environ.get("OTTO_SEED", "1")
    res = subprocess.run(
        [str(BIN), "--otto-arm", arm, "--seed", seed],
        check=True,
        capture_output=True,
        text=True,
    )
    payload = json.loads(res.stdout)
    metrics = payload["metrics"]
    metrics_path = os.environ.get("OTTO_METRICS")
    if metrics_path:
        with open(metrics_path, "w", encoding="utf-8") as fh:
            json.dump(metrics, fh)
    print(f"arm={arm} seed={seed} metrics={metrics}")


if __name__ == "__main__":
    main()
