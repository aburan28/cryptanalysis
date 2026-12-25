#!/usr/bin/env python3
"""Otto arm wrapper for deg3-cover-bench (reads OTTO_SEED, writes OTTO_METRICS)."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / "native" / "target" / "release" / "deg3-cover-bench"


def main() -> None:
    arm = sys.argv[1]
    seed = os.environ.get("OTTO_SEED", "101")
    out = subprocess.check_output(
        [str(BIN), "otto-arm", "--arm", arm, "--seed", seed],
        text=True,
    ).strip()
    metrics_path = os.environ.get("OTTO_METRICS")
    if metrics_path:
        Path(metrics_path).write_text(out + "\n", encoding="utf-8")
    print(out)


if __name__ == "__main__":
    main()
