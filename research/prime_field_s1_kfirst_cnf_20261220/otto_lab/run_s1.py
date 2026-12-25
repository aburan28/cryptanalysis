#!/usr/bin/env python3
"""Pinned Otto runner wrapper for Experiment S1."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parent.parent / "native" / "target" / "release" / "s1_kfirst_cnf"

def main() -> int:
    seed = os.environ["OTTO_SEED"]
    metrics_path = os.environ["OTTO_METRICS"]
    cmd = [str(BIN), "--otto-one", *sys.argv[1:], seed]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        return proc.returncode
    data = json.loads(proc.stdout.strip())
    with open(metrics_path, "w", encoding="utf-8") as fh:
        json.dump(data, fh)
    print(proc.stdout.strip())
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
