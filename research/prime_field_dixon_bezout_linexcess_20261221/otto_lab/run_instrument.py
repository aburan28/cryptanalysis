#!/usr/bin/env python3
"""Pinned Otto experiment runner driving the compiled Rust instrument.

If `../native/target/release/dixon-bezout-linexcess` was cleaned post-run,
compiles into an ephemeral temporary target directory so the worktree stays clean.
"""
from __future__ import annotations

import os
from pathlib import Path
import subprocess
import sys
import tempfile

LAB_DIR = Path(__file__).resolve().parent
EXP_DIR = LAB_DIR.parent
NATIVE_DIR = EXP_DIR / "native"
REL_BIN = NATIVE_DIR / "target" / "release" / "dixon-bezout-linexcess"


def build_env() -> dict[str, str]:
    env = dict(os.environ)
    home = os.path.expanduser("~")
    extra = [
        f"{home}/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin",
        f"{home}/.elan/bin",
        f"{home}/.local/bin",
    ]
    env["PATH"] = ":".join(extra + [env.get("PATH", "")])
    env["RAYON_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    return env


def main() -> int:
    suite = sys.argv[1] if len(sys.argv) > 1 else "part_a"
    env = build_env()
    if REL_BIN.is_file() and os.access(REL_BIN, os.X_OK):
        r = subprocess.run(
            [str(REL_BIN), "--otto-mode", "--suite", suite],
            cwd=str(LAB_DIR),
            env=env,
            check=False,
        )
        return r.returncode

    with tempfile.TemporaryDirectory(prefix="otto_rust_target_") as tmp_target:
        env["CARGO_TARGET_DIR"] = tmp_target
        b = subprocess.run(
            ["cargo", "build", "--release", "--quiet"],
            cwd=str(NATIVE_DIR),
            env=env,
            check=False,
        )
        if b.returncode != 0:
            return b.returncode
        built_bin = Path(tmp_target) / "release" / "dixon-bezout-linexcess"
        r = subprocess.run(
            [str(built_bin), "--otto-mode", "--suite", suite],
            cwd=str(LAB_DIR),
            env=env,
            check=False,
        )
        return r.returncode


if __name__ == "__main__":
    raise SystemExit(main())
