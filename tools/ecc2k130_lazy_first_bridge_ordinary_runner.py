"""Frozen four-target ordinary gate for exact group-root first-bridge SAT."""

from pathlib import Path

import ecc2k130_two_arm_ordinary_runner as baseline


ROOT = Path(__file__).resolve().parents[1]
baseline.OUT = ROOT / ".resume/lazy-first-bridge-ordinary"
baseline.BINARY = (
    ROOT
    / ".resume/lazy-first-bridge-ordinary-cold-target/release/examples/ecc2k130_two_arm_ordinary"
)
baseline.MODE = "query-lazy-bridge"


if __name__ == "__main__":
    baseline.main()
