#!/usr/bin/env python3
"""Otto harness launcher for FAREY-NOWRAP-INTEGER-SEMAEV-20261221.

Delegates all curve, Half-GCD, and integer Semaev arithmetic to the standalone
Rust crate in `../native/`. If `../native/target/` was cleaned after packaging,
builds into `/tmp/farey-nowrap-otto-target` so `otto replay` works cleanly.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
NATIVE = HERE.parent / "native"


def resolve_binary() -> Path:
    direct = NATIVE / "target" / "release" / "farey-nowrap-semaev"
    if direct.is_file() and os.access(direct, os.X_OK):
        return direct
    tmp_target = Path("/tmp/farey-nowrap-otto-target")
    cached = tmp_target / "release" / "farey-nowrap-semaev"
    if cached.is_file() and os.access(cached, os.X_OK):
        return cached
    env = dict(os.environ)
    tc_bin = Path.home() / ".rustup" / "toolchains" / "1.98.0-x86_64-unknown-linux-gnu" / "bin"
    if tc_bin.is_dir():
        env["PATH"] = f"{tc_bin}:{env.get('PATH', '')}"
    cargo = shutil.which("cargo", path=env.get("PATH"))
    if not cargo:
        raise SystemExit("cargo not found in PATH")
    subprocess.run(
        [
            cargo,
            "build",
            "--release",
            "--manifest-path",
            str(NATIVE / "Cargo.toml"),
            "--target-dir",
            str(tmp_target),
        ],
        env=env,
        check=True,
    )
    return cached


def main() -> None:
    if len(sys.argv) != 3:
        raise SystemExit("usage: instrument.py <smoothness|collector> <arm>")
    mode, arm = sys.argv[1], sys.argv[2]
    seed = os.environ["OTTO_SEED"]
    metrics_path = os.environ["OTTO_METRICS"]
    binary = resolve_binary()
    subprocess.run(
        [
            str(binary),
            "--otto-mode",
            mode,
            "--arm",
            arm,
            "--seed",
            seed,
            "--metrics",
            metrics_path,
        ],
        check=True,
    )


if __name__ == "__main__":
    main()
