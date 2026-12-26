"""Frozen four-target ordinary gate for exact three-leaf group-root SAT."""

from pathlib import Path

import ecc2k130_two_arm_ordinary_runner as baseline


ROOT = Path(__file__).resolve().parents[1]
baseline.OUT = ROOT / ".resume/three-leaf-ordinary"
baseline.BINARY = (
    ROOT
    / ".resume/three-leaf-ordinary-cold-target/release/examples/ecc2k130_two_arm_ordinary"
)
baseline.MODE = "query-three-leaf"


if __name__ == "__main__":
    baseline.main()
