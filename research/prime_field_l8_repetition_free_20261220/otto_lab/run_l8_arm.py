#!/usr/bin/env python3
"""Otto arm wrapper for Experiment L8 (repetition-free smooth set MITM decoder)."""

import json
import os
import subprocess
import sys

LAB_DIR = os.path.dirname(os.path.abspath(__file__))
BIN_PATH = os.path.abspath(
    os.path.join(LAB_DIR, "..", "native", "target", "release", "l8_repetition_free")
)


def main() -> None:
    if len(sys.argv) < 2:
        sys.stderr.write("usage: run_l8_arm.py <rep_allowed|rep_free>\n")
        sys.exit(2)
    arm = sys.argv[1]
    seed = os.environ["OTTO_SEED"]
    proc = subprocess.run(
        [BIN_PATH, "--otto-seed", arm, seed],
        check=True,
        capture_output=True,
        text=True,
    )
    metrics = json.loads(proc.stdout.strip())
    if metrics.get("invalid_relations", 0) != 0:
        sys.exit(f"invalid_relations={metrics['invalid_relations']}")
    with open(os.environ["OTTO_METRICS"], "w") as fh:
        json.dump(metrics, fh)
    print(f"arm={arm} seed={seed} decoder_group_ops={metrics['decoder_group_ops']}")


if __name__ == "__main__":
    main()
