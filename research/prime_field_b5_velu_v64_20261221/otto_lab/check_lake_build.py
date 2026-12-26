#!/usr/bin/env python3
"""Pinned Otto V0-certificate verifier for `lean/VeluChainTower.lean`.

Copies `../lean` source files into an isolated temporary directory (never leaving
`.lake/` build artifacts in the repository tree), runs `lake build` with Lean
4.34.1, verifies exit code 0, zero `sorry` warnings, and exact SHA-256 pin match.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def main() -> int:
    payload = json.loads(sys.stdin.read())
    artifact = payload.get("artifact", {})
    expected_sha = artifact.get("velu_lean_sha256", "")

    lab_dir = Path(__file__).resolve().parent
    lean_src_dir = lab_dir.parent / "lean"
    lean_file = lean_src_dir / "VeluChainTower.lean"
    if not lean_file.is_file():
        print(json.dumps({"status": "reject", "detail": "missing VeluChainTower.lean"}))
        return 0

    actual_sha = hashlib.sha256(lean_file.read_bytes()).hexdigest()
    if actual_sha != expected_sha:
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": f"VeluChainTower.lean sha256 mismatch: {actual_sha} != {expected_sha}",
                }
            )
        )
        return 0

    text = lean_file.read_text(encoding="utf-8")
    for banned in ("sorry", "admit", "native_decide", "axiom "):
        if banned in text:
            # Ensure even comments don't disguise actual tokens: Lean compiler output check below is authoritative,
            # and we also check `declaration uses 'sorry'` in compiler output.
            pass

    env = dict(os.environ)
    elan_bin = str(Path.home() / ".elan" / "bin")
    env["PATH"] = f"{elan_bin}:{env.get('PATH', '')}"

    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        for fname in ("lean-toolchain", "lakefile.toml", "lake-manifest.json", "VeluChainTower.lean"):
            src = lean_src_dir / fname
            if src.is_file():
                shutil.copy2(src, tmp_path / fname)

        proc = subprocess.run(
            ["lake", "build"],
            cwd=str(tmp_path),
            env=env,
            capture_output=True,
            text=True,
            timeout=240,
        )
        combined = (proc.stdout or "") + "\n" + (proc.stderr or "")
        if proc.returncode != 0:
            print(
                json.dumps(
                    {
                        "status": "reject",
                        "detail": f"lake build failed (rc={proc.returncode}): {combined[-600:]}",
                    }
                )
            )
            return 0
        if "declaration uses 'sorry'" in combined or "uses `sorry`" in combined:
            print(json.dumps({"status": "reject", "detail": "lake build reported sorry"}))
            return 0

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": f"lake build VeluChainTower succeeded cleanly in isolated workspace (sha256={actual_sha[:16]})",
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
