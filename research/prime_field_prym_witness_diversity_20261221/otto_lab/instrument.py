#!/usr/bin/env python3
"""Pinned Otto experiment instrument wrapping the standalone Rust engine."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

LAB_DIR = Path(__file__).resolve().parent
STUDY_DIR = LAB_DIR.parent
NATIVE_DIR = STUDY_DIR / "native"
REL_BIN = NATIVE_DIR / "target" / "release" / "prym-witness-diversity"
TMP_TARGET = Path("/tmp/prym-witness-diversity-otto-target")
TMP_BIN = TMP_TARGET / "release" / "prym-witness-diversity"


def resolve_binary() -> Path:
    if REL_BIN.is_file() and os.access(REL_BIN, os.X_OK):
        return REL_BIN
    if TMP_BIN.is_file() and os.access(TMP_BIN, os.X_OK):
        return TMP_BIN
    env = dict(os.environ)
    tc_bin = Path.home() / ".rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin"
    if tc_bin.is_dir():
        env["PATH"] = f"{tc_bin}:{env.get('PATH', '')}"
    cargo = tc_bin / "cargo"
    cmd = [str(cargo) if cargo.is_file() else "cargo", "build", "--release", "--quiet",
           "--manifest-path", str(NATIVE_DIR / "Cargo.toml"),
           "--target-dir", str(TMP_TARGET)]
    subprocess.run(cmd, check=True, env=env)
    return TMP_BIN


def main() -> int:
    if len(sys.argv) != 3:
        print("usage: instrument.py <mode> <arm>", file=sys.stderr)
        return 2
    mode, arm = sys.argv[1], sys.argv[2]
    seed = os.environ["OTTO_SEED"]
    metrics_path = os.environ.get("OTTO_METRICS")
    binary = resolve_binary()
    proc = subprocess.run(
        [str(binary), "--otto-run", mode, arm, seed],
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        return proc.returncode
    if metrics_path:
        Path(metrics_path).write_text(proc.stdout, encoding="utf-8")
    sys.stdout.write(proc.stdout)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
