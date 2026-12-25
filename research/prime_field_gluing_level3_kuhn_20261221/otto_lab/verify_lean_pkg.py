#!/usr/bin/env python3
"""Pinned Otto V0-certificate verifier for ../lean/Level3KuhnGluing.lean.

Copies the zero-dependency Lean 4 package into an isolated TemporaryDirectory
(so ../lean/.lake is never created or dirtied during `otto audit --reverify`),
verifies the SHA-256 digest of Level3KuhnGluing.lean, zero `sorry` tokens, and
`lake build` exit code 0.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def main() -> None:
    payload = json.loads(sys.stdin.read())
    artifact = payload.get("artifact", {})
    expected_sha = artifact.get("lean_file_sha256", "")
    here = Path(__file__).resolve().parent
    lean_src = (here / ".." / "lean").resolve()
    lean_file = lean_src / "Level3KuhnGluing.lean"
    if not lean_file.is_file():
        print(json.dumps({"status": "reject", "detail": "Level3KuhnGluing.lean missing"}))
        return

    raw = lean_file.read_bytes()
    actual_sha = hashlib.sha256(raw).hexdigest()
    if actual_sha != expected_sha:
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": f"sha256 mismatch: got {actual_sha}, want {expected_sha}",
                }
            )
        )
        return

    text = raw.decode("utf-8")
    # Strip comments before checking for sorry / native_decide
    no_block = re.sub(r"/-.*?-/", "", text, flags=re.S)
    no_comments = re.sub(r"--[^\n]*", "", no_block)
    for bad in ("sorry", "sorryAx", "native_decide", "axiom"):
        if re.search(rf"\b{bad}\b", no_comments):
            print(json.dumps({"status": "reject", "detail": f"forbidden token {bad}"}))
            return

    env = dict(os.environ)
    elan_bin = os.path.expanduser("~/.elan/bin")
    env["PATH"] = f"{elan_bin}:{env.get('PATH', '')}"
    lake_bin = shutil.which("lake", path=env["PATH"])
    if not lake_bin:
        sys.exit(2)

    with tempfile.TemporaryDirectory(prefix="otto-lean-check-") as tmp:
        dst = Path(tmp) / "lean"
        dst.mkdir(parents=True, exist_ok=True)
        for name in ("lean-toolchain", "lakefile.toml", "lake-manifest.json", "Level3KuhnGluing.lean"):
            s = lean_src / name
            if s.is_file():
                shutil.copy2(s, dst / name)
        proc = subprocess.run(
            [lake_bin, "build"],
            cwd=str(dst),
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
        )
        if proc.returncode != 0:
            print(
                json.dumps(
                    {
                        "status": "reject",
                        "detail": f"lake build failed ({proc.returncode}): {proc.stdout}\n{proc.stderr}",
                    }
                )
            )
            return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": f"lake build Level3KuhnGluing succeeded (0 sorry, sha256={actual_sha[:16]}...)",
            }
        )
    )


if __name__ == "__main__":
    main()
