"""Frozen four-target exact target-root ordinary panel."""

from pathlib import Path

import ecc2k130_two_arm_ordinary_runner as baseline


ROOT = Path(__file__).resolve().parents[1]
baseline.OUT = ROOT / ".resume/target-root-ordinary"
baseline.BINARY = (
    ROOT
    / ".resume/target-root-cold-target/release/examples/ecc2k130_two_arm_ordinary"
)
baseline.MODE = "query-target-root-bridge"


if __name__ == "__main__":
    baseline.main()
