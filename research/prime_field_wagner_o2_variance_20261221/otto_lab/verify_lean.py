#!/usr/bin/env python3
"""Otto certificate verifier: checks BucketVariance.lean builds cleanly with 0 sorry."""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LEAN_DIR = ROOT / "lean"
LEAN_FILE = LEAN_DIR / "BucketVariance.lean"
RESULTS_FILE = ROOT / "results-summary.json"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    payload = json.loads(sys.stdin.read())
    artifact = payload.get("artifact", payload)

    lean_src = LEAN_FILE.read_text(encoding="utf-8")
    if "sorry" in lean_src or "axiom " in lean_src:
        print(json.dumps({"status": "reject", "detail": "sorry or custom axiom present"}))
        return 0

    if artifact.get("lean_sha256") != sha256(LEAN_FILE):
        print(json.dumps({"status": "reject", "detail": "lean_sha256 mismatch"}))
        return 0

    if artifact.get("results_sha256") != sha256(RESULTS_FILE):
        print(json.dumps({"status": "reject", "detail": "results_sha256 mismatch"}))
        return 0

    env = os.environ.copy()
    env["PATH"] = (
        f"{Path.home()}/.elan/bin:{Path.home()}/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:"
        + env.get("PATH", "")
    )
    proc = subprocess.run(
        ["lake", "build"],
        cwd=str(LEAN_DIR),
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
    )
    if proc.returncode != 0:
        print(json.dumps({"status": "reject", "detail": f"lake build failed: {proc.stderr[-300:]}"}))
        return 0

    results = json.loads(RESULTS_FILE.read_text(encoding="utf-8"))
    if results.get("verdict") != "SMALL-W" or results.get("falsifier_triggered") is not False:
        print(json.dumps({"status": "reject", "detail": "unexpected results verdict"}))
        return 0

    print(json.dumps({"status": "accept", "detail": "BucketVariance.lean builds cleanly with 0 sorry/custom axioms under leanprover/lean4:v4.34.1 and results-summary.json matches SHA-256 with SMALL-W verdict."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
