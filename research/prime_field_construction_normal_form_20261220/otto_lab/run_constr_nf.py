#!/usr/bin/env python3
"""Thin launcher for Otto harness -> compiled Rust constr_nf binary."""
import os
import subprocess
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parent.parent / "native" / "target" / "release" / "constr_nf"
res = subprocess.run([str(BIN), "--otto-arm", sys.argv[1], sys.argv[2]], env=os.environ)
raise SystemExit(res.returncode)
