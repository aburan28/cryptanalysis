#!/usr/bin/env python3
"""Pinned Otto runner for SYN-S3 no-wrap closedness screen.

Invokes the standalone zero-dep Rust binary `syn_s3_closedness --otto-arm <arm> --seed <seed>`,
reads `OTTO_SEED`, and writes integer metrics to `OTTO_METRICS`.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

LAB_DIR = Path(__file__).resolve().parent
BIN = LAB_DIR.parent / "native" / "target" / "release" / "syn_s3_closedness"


def main() -> None:
    if len(sys.argv) < 2:
        sys.stderr.write("usage: run_arm.py <arm>\n")
        sys.exit(2)
    arm = sys.argv[1]
    seed = os.environ["OTTO_SEED"]
    metrics_path = os.environ["OTTO_METRICS"]
    res = subprocess.run(
        [str(BIN), "--otto-arm", arm, "--seed", str(seed)],
        capture_output=True,
        text=True,
        check=True,
    )
    Path(metrics_path).write_text(res.stdout.strip() + "\n", encoding="utf-8")
    sys.stdout.write(f"arm={arm} seed={seed} metrics={res.stdout.strip()}\n")


if __name__ == "__main__":
    main()
