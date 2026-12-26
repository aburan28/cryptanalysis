"""Frozen one-target phase-telemetry query for ECC2K-130."""

import sys
from pathlib import Path

import ecc2k130_two_arm_ordinary_runner as baseline


ROOT = Path(__file__).resolve().parents[1]
baseline.OUT = ROOT / ".resume/three-leaf-telemetry-ordinary"
baseline.BINARY = (
    ROOT
    / ".resume/three-leaf-telemetry-cold-target/release/examples/ecc2k130_two_arm_ordinary"
)
baseline.MODE = "query-three-leaf-telemetry"


if __name__ == "__main__":
    if sys.argv[1:] != ["blind-0"]:
        raise SystemExit("usage: ecc2k130_three_leaf_telemetry_ordinary_runner.py blind-0")
    baseline.main()
