#!/usr/bin/env python3
"""Otto arm runner for L10 decoder transport experiment."""
import json
import os
import subprocess
import sys
from pathlib import Path


def main() -> None:
    if len(sys.argv) != 2:
        sys.exit("usage: run_arm.py <arm>")
    arm = sys.argv[1]
    seed = int(os.environ["OTTO_SEED"])
    bin_path = Path(__file__).resolve().parent.parent / "native" / "target" / "release" / "l10_decoder_transport"
    proc = subprocess.run(
        [str(bin_path), "--otto-arm", arm, "--seed", str(seed)],
        check=True,
        capture_output=True,
        text=True,
    )
    metrics = json.loads(proc.stdout.strip())
    with open(os.environ["OTTO_METRICS"], "w", encoding="utf-8") as fh:
        json.dump(metrics, fh)
    print(f"arm={arm} seed={seed} group_ops={metrics['group_ops']} weighted_fops={metrics['weighted_fops']}")


if __name__ == "__main__":
    main()
