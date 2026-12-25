#!/usr/bin/env python3
"""Pinned Otto treatment command: best_of_2_shared_pm at p=65537, W=64."""
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BIN = HERE / "native" / "target" / "release" / "rho_bestof_k"
if not BIN.exists():
    subprocess.run(
        ["cargo", "build", "--release", "--offline"],
        cwd=HERE / "native",
        check=True,
    )
seed = os.environ.get("OTTO_SEED", "1")
r = subprocess.run(
    [str(BIN), "--single", "--curve", "p65537", "--walk", "best_of_2_shared_pm", "--w", "64", "--seed", seed],
    capture_output=True,
    text=True,
    check=True,
)
sys.stdout.write(r.stdout)
