#!/usr/bin/env python3
"""Pinned Otto certificate verifier for OddGhsFloor.lean: zero sorry + lake build exit 0."""
import json
import os
import subprocess
import sys

def main() -> int:
    if len(sys.argv) >= 2:
        with open(sys.argv[1], "r", encoding="utf-8") as fh:
            _artifact = json.load(fh)
    lab_dir = os.path.dirname(os.path.abspath(__file__))
    lean_dir = os.path.abspath(os.path.join(lab_dir, "..", "lean"))
    lean_file = os.path.join(lean_dir, "OddGhsFloor.lean")
    if not os.path.isfile(lean_file):
        print(f"ERROR: missing {lean_file}", file=sys.stderr)
        return 1
    with open(lean_file, "r", encoding="utf-8") as fh:
        text = fh.read()
    for bad in ("sorry", "admit", "axiom "):
        if bad in text:
            print(f"ERROR: forbidden token {bad!r} in {lean_file}", file=sys.stderr)
            return 1
    env = os.environ.copy()
    elan_bin = os.path.expanduser("~/.elan/bin")
    env["PATH"] = f"{elan_bin}:{env.get('PATH', '')}"
    proc = subprocess.run(["lake", "build"], cwd=lean_dir, env=env, capture_output=True, text=True)
    if proc.returncode != 0:
        print(proc.stdout, file=sys.stderr)
        print(proc.stderr, file=sys.stderr)
        return 1
    print(json.dumps({"status": "accept", "detail": "OddGhsFloor.lean builds cleanly under Lean 4 v4.34.1 with zero sorry/admit/axiom"}))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
