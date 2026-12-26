#!/usr/bin/env python3
"""Pinned Otto treatment command: best_of_2_shared_pm at p=65537, W=64."""
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BIN = HERE.parent / "native" / "target" / "release" / "rho_bestof_k"
if not BIN.exists():
    subprocess.run(["cargo", "build", "--release", "--offline"], cwd=HERE.parent / "native", check=True)
seed = os.environ.get("OTTO_SEED", "1")
r = subprocess.run(
    [str(BIN), "--single", "--curve", "p65537", "--walk", "best_of_2_shared_pm", "--w", "64", "--seed", seed],
    capture_output=True,
    text=True,
    check=True,
)
obj = json.loads(r.stdout)
metrics_path = os.environ.get("OTTO_METRICS")
if metrics_path:
    Path(metrics_path).write_text(json.dumps({"cost_w10": obj["cost_w10"], "cost_w30": obj["cost_w30"], "steps": obj["steps"]}))
sys.stdout.write(r.stdout)
