#!/usr/bin/env python3
"""Verifier for the Lean 4 formalization MinorsDeterminant.lean."""
import json
import os
import subprocess
import sys
from pathlib import Path

lean_dir = Path(__file__).resolve().parent.parent / "lean"
env = os.environ.copy()
env["PATH"] = f"{os.path.expanduser('~/.elan/bin')}:{env.get('PATH', '')}"

proc = subprocess.run(
    ["lake", "build"],
    cwd=lean_dir,
    env=env,
    capture_output=True,
    text=True,
    timeout=120,
)
ok = proc.returncode == 0 and "sorryAx" not in proc.stdout and "sorryAx" not in proc.stderr
print(json.dumps({
    "ok": ok,
    "exit_code": proc.returncode,
    "no_sorry": "sorryAx" not in (proc.stdout + proc.stderr),
}))
sys.exit(0 if ok else 1)
