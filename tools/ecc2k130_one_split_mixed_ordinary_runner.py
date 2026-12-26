"""Frozen four-target ordinary gate for the one-split mixed-XOR encoding."""

from pathlib import Path

import ecc2k130_two_arm_ordinary_runner as baseline


ROOT = Path(__file__).resolve().parents[1]
baseline.OUT = ROOT / ".resume/one-split-mixed-ordinary"
baseline.BINARY = (
    ROOT
    / ".resume/one-split-mixed-ordinary-cold-target/release/examples/ecc2k130_two_arm_ordinary"
)
baseline.MODE = "query-mixed"


if __name__ == "__main__":
    baseline.main()
