#!/usr/bin/env python3
"""Pinned Otto launcher driving the compiled Rust trilinear-s3-bsgs instrument."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

LAB_DIR = Path(__file__).resolve().parent
NATIVE_DIR = LAB_DIR.parent / "native"
BIN_PATH = NATIVE_DIR / "target" / "release" / "trilinear-s3-bsgs"
RUST_BIN = Path.home() / ".rustup" / "toolchains" / "1.98.0-x86_64-unknown-linux-gnu" / "bin"


def ensure_binary() -> Path:
    if BIN_PATH.is_file():
        return BIN_PATH
    env = dict(os.environ)
    env["PATH"] = f"{RUST_BIN}:{env.get('PATH', '')}"
    subprocess.run(
        ["cargo", "build", "--release", "--quiet", "--manifest-path", str(NATIVE_DIR / "Cargo.toml")],
        env=env,
        check=True,
    )
    return BIN_PATH


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit("usage: run_otto_arm.py <arm>")
    arm = sys.argv[1]
    seed = int(os.environ["OTTO_SEED"])
    metrics_path = os.environ["OTTO_METRICS"]
    binary = ensure_binary()
    subprocess.run(
        [str(binary), "--otto-arm", arm, "--seed", str(seed), "--out", metrics_path],
        check=True,
    )


if __name__ == "__main__":
    main()
