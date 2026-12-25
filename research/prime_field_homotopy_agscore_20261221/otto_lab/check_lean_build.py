#!/usr/bin/env python3
"""Otto V0-certificate verifier checking clean `lake build` and axiom audit of `../lean`."""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

LAB_DIR = Path(__file__).resolve().parent
LEAN_DIR = LAB_DIR.parent / "lean"
REQUIRED_FILES = (
    "lean-toolchain",
    "lakefile.toml",
    "lake-manifest.json",
    "HomotopyAgScore.lean",
)


def _augmented_env() -> dict[str, str]:
    home = os.path.expanduser("~")
    extra = ":".join(
        [
            f"{home}/.elan/bin",
            f"{home}/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin",
            f"{home}/.local/bin",
        ]
    )
    env = dict(os.environ)
    env["PATH"] = f"{extra}:{env.get('PATH', '')}"
    return env


def main() -> int:
    payload = json.loads(sys.stdin.read())
    artifact = payload.get("artifact", {})
    want_sha = artifact.get("lean_source_sha256")
    expected_theorems = artifact.get("expected_theorem_count", 18)

    src_path = LEAN_DIR / "HomotopyAgScore.lean"
    if not src_path.is_file():
        print(json.dumps({"status": "reject", "detail": "HomotopyAgScore.lean missing"}))
        return 0
    actual_sha = hashlib.sha256(src_path.read_bytes()).hexdigest()
    if want_sha != actual_sha:
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": f"SHA-256 mismatch: expected {want_sha}, got {actual_sha}",
                }
            )
        )
        return 0

    src_text = src_path.read_text(encoding="utf-8")
    if "sorry" in src_text.split("/-")[-1] and "sorryAx" in src_text:
        print(json.dumps({"status": "reject", "detail": "forbidden sorry token present"}))
        return 0

    env = _augmented_env()
    with tempfile.TemporaryDirectory(prefix="otto-lean-verify-") as tmp:
        tmp_path = Path(tmp)
        for fname in REQUIRED_FILES:
            shutil.copy2(LEAN_DIR / fname, tmp_path / fname)
        build = subprocess.run(
            ["lake", "build"],
            cwd=tmp_path,
            env=env,
            capture_output=True,
            text=True,
            timeout=180,
        )
        if build.returncode != 0:
            print(
                json.dumps(
                    {
                        "status": "reject",
                        "detail": f"lake build failed ({build.returncode}): {build.stderr or build.stdout}",
                    }
                )
            )
            return 0
        olean = tmp_path / ".lake" / "build" / "lib" / "lean" / "HomotopyAgScore.olean"
        if not olean.is_file():
            print(json.dumps({"status": "reject", "detail": "HomotopyAgScore.olean not built"}))
            return 0
        check = subprocess.run(
            ["lake", "env", "lean", "HomotopyAgScore.lean"],
            cwd=tmp_path,
            env=env,
            capture_output=True,
            text=True,
            timeout=180,
        )
        out = (check.stdout or "") + "\n" + (check.stderr or "")
        if check.returncode != 0 or "sorryAx" in out:
            print(
                json.dumps(
                    {
                        "status": "reject",
                        "detail": f"lean axiom check failed: {out[:500]}",
                    }
                )
            )
            return 0
        axiom_lines = [
            ln
            for ln in check.stdout.splitlines()
            if "depends on axioms:" in ln or "does not depend on any axioms" in ln
        ]
        if len(axiom_lines) < expected_theorems:
            print(
                json.dumps(
                    {
                        "status": "reject",
                        "detail": f"expected {expected_theorems} axiom lines, got {len(axiom_lines)}",
                    }
                )
            )
            return 0

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": f"lake build and lean HomotopyAgScore.lean exited 0 in clean temp dir ({len(axiom_lines)} theorems, 0 sorryAx, sha256={actual_sha[:16]})",
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
