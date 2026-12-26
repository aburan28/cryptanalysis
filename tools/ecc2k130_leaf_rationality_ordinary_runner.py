"""Frozen four-target ordinary panel for exact leaf rationality theory."""

from pathlib import Path

import ecc2k130_two_arm_ordinary_runner as baseline


ROOT = Path(__file__).resolve().parents[1]
baseline.OUT = ROOT / ".resume/leaf-rationality-ordinary"
baseline.BINARY = (
    ROOT / ".resume/leaf-rationality-cold-target/release/examples/ecc2k130_two_arm_ordinary"
)
baseline.MODE = "query-target-root-leaf"


if __name__ == "__main__":
    baseline.main()
