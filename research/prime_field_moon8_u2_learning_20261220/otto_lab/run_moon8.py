#!/usr/bin/env python3
"""Otto harness wrapper for MOON-8 native Rust spectral evaluator.

Invokes the compiled zero-dep Rust binary `moon8_u2_learning --otto-arm ...`
and writes exact integer metrics to `$OTTO_METRICS`.
"""
import json
import os
import subprocess
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parent.parent / "native" / "target" / "release" / "moon8_u2_learning"


def main() -> None:
    if not BIN.is_file():
        sys.exit(f"missing release binary: {BIN}")
    seed = int(os.environ["OTTO_SEED"])
    metrics_path = os.environ["OTTO_METRICS"]
    cmd = [str(BIN), "--otto-arm", sys.argv[1], "--seed", str(seed)] + sys.argv[2:]
    out = subprocess.check_output(cmd, text=True).strip()
    metrics = json.loads(out)
    with open(metrics_path, "w", encoding="utf-8") as fh:
        json.dump(metrics, fh)
    print(out)


if __name__ == "__main__":
    main()
