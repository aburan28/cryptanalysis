#!/usr/bin/env python3
"""Otto arm runner for GEN-JAC-COBOUNDARY-AND-MOV."""
import json
import os
import subprocess
import sys
from pathlib import Path


def main() -> None:
    if len(sys.argv) != 2:
        sys.exit(
            "usage: run_arm.py <ordinary_prime_order|ordinary_prime_order_aa|"
            "ordinary_cuspidal_ga|ordinary_nodal_gm|anomalous_ga_transfer|"
            "kemb1_gm_ic_transfer|kemb2_inert_gm_transfer>"
        )
    arm = sys.argv[1]
    seed = os.environ["OTTO_SEED"]
    metrics_path = os.environ["OTTO_METRICS"]
    binary = (
        Path(__file__).resolve().parent.parent
        / "native"
        / "target"
        / "release"
        / "genjac-coboundary"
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
