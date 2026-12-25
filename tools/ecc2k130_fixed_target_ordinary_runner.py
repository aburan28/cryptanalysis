"""Reuse the frozen four-target process limits with isolated A/B receipts."""

from pathlib import Path

import ecc2k130_two_arm_ordinary_runner as baseline


ROOT = Path(__file__).resolve().parents[1]
baseline.OUT = ROOT / ".resume/fixed-target-ordinary"
baseline.BINARY = (
    ROOT
    / ".resume/fixed-target-ordinary-cold-target/release/examples/ecc2k130_two_arm_ordinary"
)


if __name__ == "__main__":
    baseline.main()
