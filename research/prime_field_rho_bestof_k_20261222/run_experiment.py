#!/usr/bin/env python3
"""Run the RHO-BESTOF-K-INDEGREE-20261222 full grid + A/A control."""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
NATIVE = HERE / "native"
DATA = HERE / "data"
DATA.mkdir(parents=True, exist_ok=True)
BIN = NATIVE / "target" / "release" / "rho_bestof_k"

if not BIN.exists():
    subprocess.run(["cargo", "build", "--release"], cwd=NATIVE, check=True)

r = subprocess.run(
    [
        str(BIN),
        "--out",
        str(DATA / "grid.jsonl"),
        "--aa-out",
        str(DATA / "aa.jsonl"),
    ],
    capture_output=True,
    text=True,
    check=True,
)
sys.stdout.write(r.stdout)
