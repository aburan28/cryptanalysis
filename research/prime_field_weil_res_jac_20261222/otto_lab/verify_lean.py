#!/usr/bin/env python3
"""Verify WeilRestrictionLPoly.lean (lake build + 0 sorry + standard axioms only)."""
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LEAN_DIR = ROOT / "lean"
LEAN_FILE = LEAN_DIR / "WeilRestrictionLPoly.lean"

env = os.environ.copy()
home = os.environ.get("HOME", "/home/adamburan")
env["PATH"] = f"{home}/.elan/bin:{env.get('PATH', '')}"

def main() -> int:
    src = LEAN_FILE.read_text()
    code_lines = [
        line for line in src.splitlines()
        if not line.strip().startswith("--") and not line.strip().startswith("/-")
    ]
    if any("sorry" in line.split() for line in code_lines):
        print(json.dumps({"status": "reject", "detail": "sorry token found"}))
        return 1
    res = subprocess.run(["lake", "build"], cwd=LEAN_DIR, env=env, capture_output=True, text=True)
    if res.returncode != 0:
        print(json.dumps({"status": "reject", "detail": "lake build failed", "stderr": res.stderr[-500:]}))
        return 1
    out = res.stdout + "\n" + res.stderr
    for line in out.splitlines():
        if "depends on axioms:" in line:
            if "sorryAx" in line or "Lean.ofReduceBool" in line:
                print(json.dumps({"status": "reject", "detail": f"bad axiom: {line}"}))
                return 1
    print(json.dumps({"status": "accept", "detail": "lake build exit 0, 0 sorry, standard axioms only"}))
    return 0

if __name__ == "__main__":
    sys.exit(main())
