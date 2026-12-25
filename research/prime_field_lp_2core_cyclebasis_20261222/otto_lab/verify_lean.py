#!/usr/bin/env python3
"""Otto certificate verifier for LargePrimeCycle.lean (lake build + zero sorry)."""
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LEAN_DIR = ROOT / "lean"
LEAN_FILE = LEAN_DIR / "LargePrimeCycle.lean"

env = os.environ.copy()
home = os.environ.get("HOME", "/home/adamburan")
env["PATH"] = f"{home}/.elan/bin:{env.get('PATH', '')}"

def main() -> int:
    _artifact = json.loads(Path(sys.argv[1]).read_text()) if len(sys.argv) > 1 else {}
    src = LEAN_FILE.read_text()
    code_lines = [
        line for line in src.splitlines()
        if not line.strip().startswith("--") and not line.strip().startswith("/-")
    ]
    if any("sorry" in line.split() for line in code_lines):
        print(json.dumps({"status": "reject", "detail": "sorry token found"}))
        return 0
    res = subprocess.run(["lake", "build"], cwd=LEAN_DIR, env=env, capture_output=True, text=True)
    if res.returncode != 0:
        print(json.dumps({"status": "reject", "detail": "lake build failed"}))
        return 0
    print(json.dumps({"status": "accept", "detail": "lake build exit 0, 0 sorry"}))
    return 0

if __name__ == "__main__":
    sys.exit(main())
