"""Frozen four-target exact batch-32 parity ordinary panel."""

from pathlib import Path

import ecc2k130_two_arm_ordinary_runner as baseline


ROOT = Path(__file__).resolve().parents[1]
baseline.OUT = ROOT / ".resume/xor-batch32-ordinary"
baseline.BINARY = (
    ROOT
    / ".resume/xor-batch32-cold-target/release/examples/ecc2k130_two_arm_ordinary"
)
baseline.MODE = "query-three-leaf-batch32"


if __name__ == "__main__":
    baseline.main()
