#!/usr/bin/env python3
"""Pinned Otto V0-certificate verifier for `lake build` of DixonBezoutCongruence.lean.

Copies `../lean` sources into an isolated temporary directory so `lake build`
verifies from scratch without creating or relying on `../lean/.lake/`.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

LAB_DIR = Path(__file__).resolve().parent
LEAN_SRC_DIR = LAB_DIR.parent / "lean"
FILES = ("lean-toolchain", "lakefile.toml", "lake-manifest.json", "DixonBezoutCongruence.lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def reply(status: str, detail: str) -> int:
    sys.stdout.write(json.dumps({"status": status, "detail": detail}) + "\n")
    return 0


def main() -> int:
    payload = json.loads(sys.stdin.read())
    artifact = payload.get("artifact", {})
    want_sha = artifact.get("source_sha256", "")
    expected_theorems = int(artifact.get("expected_theorem_count", 11))

    lean_file = LEAN_SRC_DIR / "DixonBezoutCongruence.lean"
    if not lean_file.is_file():
        return reply("reject", "DixonBezoutCongruence.lean missing")
    have_sha = hashlib.sha256(lean_file.read_bytes()).hexdigest()
    if have_sha != want_sha:
        return reply("reject", f"SHA-256 mismatch: expected {want_sha}, got {have_sha}")

    home = os.path.expanduser("~")
    env = dict(os.environ)
    env["PATH"] = f"{home}/.elan/bin:" + env.get("PATH", "")

    with tempfile.TemporaryDirectory(prefix="otto_lake_verify_") as tmp:
        tmp_path = Path(tmp)
        for fname in FILES:
            src = LEAN_SRC_DIR / fname
            if src.is_file():
                shutil.copy2(src, tmp_path / fname)

        build = subprocess.run(
            ["lake", "build"],
            cwd=str(tmp_path),
            env=env,
            capture_output=True,
            text=True,
            timeout=180,
            check=False,
        )
        if build.returncode != 0:
            return reply("reject", f"lake build failed: {build.stdout}\n{build.stderr}")

        ax = subprocess.run(
            ["lean", "DixonBezoutCongruence.lean"],
            cwd=str(tmp_path),
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
            check=False,
        )
        out = (ax.stdout or "") + "\n" + (ax.stderr or "")
        if ax.returncode != 0 or "sorryAx" in out or "declaration uses 'sorry'" in out:
            return reply("reject", f"lean axiom audit failed: {out}")

        checked = 0
        for m in re.finditer(r"'([^']+)' depends on axioms: \[([^\]]*)\]", out):
            checked += 1
            axs = {a.strip() for a in m.group(2).split(",") if a.strip()}
            if not axs.issubset(ALLOWED_AXIOMS):
                return reply("reject", f"disallowed axioms on {m.group(1)}: {sorted(axs)}")
        for _ in re.finditer(r"'([^']+)' does not depend on any axioms", out):
            checked += 1

        if checked < expected_theorems:
            return reply("reject", f"checked {checked} theorems, expected >= {expected_theorems}")

    return reply(
        "accept",
        f"lake build exit 0 in clean sandbox; {checked} theorems verified with standard axioms only",
    )


if __name__ == "__main__":
    raise SystemExit(main())
