#!/usr/bin/env python3
"""Pinned Otto arm runner for L7-VOLCANO-ROUTER-20261221.

Reads OTTO_ARM, OTTO_SEED (0..99), and OTTO_METRICS from the environment and
invokes the standalone Rust engine (`../native`) on the frozen `../SEEDS.json`.
If `../native/target/release/l7-volcano-router` was cleaned, builds into a
temporary directory outside the git worktree so the repository stays clean.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXP_DIR = HERE.parent
SEEDS = EXP_DIR / "SEEDS.json"
NATIVE_DIR = EXP_DIR / "native"
REL_BIN = NATIVE_DIR / "target" / "release" / "l7-volcano-router"


def resolve_binary() -> Path:
    if REL_BIN.is_file() and os.access(REL_BIN, os.X_OK):
        return REL_BIN
    tmp_target = Path(tempfile.gettempdir()) / "l7_volcano_router_otto_target"
    bin_path = tmp_target / "release" / "l7-volcano-router"
    if not (bin_path.is_file() and os.access(bin_path, os.X_OK)):
        cargo = shutil.which("cargo") or str(
            Path.home() / ".rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin/cargo"
        )
        env = dict(os.environ, CARGO_TARGET_DIR=str(tmp_target))
        subprocess.run(
            [cargo, "build", "--release", "--manifest-path", str(NATIVE_DIR / "Cargo.toml")],
            env=env,
            check=True,
            capture_output=True,
        )
    return bin_path


def main() -> None:
    arm = os.environ["OTTO_ARM"]
    seed = int(os.environ["OTTO_SEED"])
    metrics_out = os.environ["OTTO_METRICS"]
    binary = resolve_binary()
    subprocess.run(
        [
            str(binary),
            "--seeds",
            str(SEEDS),
            "--otto-arm",
            arm,
            "--otto-seed",
            str(seed),
            "--otto-metrics",
            metrics_out,
        ],
        check=True,
    )


if __name__ == "__main__":
    main()
