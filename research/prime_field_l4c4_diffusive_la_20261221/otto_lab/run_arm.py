#!/usr/bin/env python3
"""Deterministic Otto runner invoking the standalone Rust binary for one arm & seed."""
from __future__ import annotations

import os
import pathlib
import subprocess
import sys


def main() -> int:
    if len(sys.argv) != 3:
        print("usage: run_arm.py <l4|c4> <arm>", file=sys.stderr)
        return 2
    mode, arm = sys.argv[1], sys.argv[2]
    seed = int(os.environ.get("OTTO_SEED", "1"))
    lab_dir = pathlib.Path(__file__).resolve().parent
    native_dir = lab_dir.parent / "native"
    bin_path = native_dir / "target" / "release" / "prime_field_l4c4_diffusive_la"

    env = dict(os.environ)
    home = os.path.expanduser("~")
    extra_path = f"{home}/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:{home}/.elan/bin:{home}/.local/bin"
    env["PATH"] = f"{extra_path}:{env.get('PATH', '')}"

    if bin_path.is_file():
        cmd = [str(bin_path), "--otto-mode", mode, "--arm", arm, "--seed", str(seed)]
    else:
        cmd = [
            "cargo",
            "run",
            "--release",
            "--quiet",
            "--manifest-path",
            str(native_dir / "Cargo.toml"),
            "--",
            "--otto-mode",
            mode,
            "--arm",
            arm,
            "--seed",
            str(seed),
        ]
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True, check=True)
    metrics_path = os.environ.get("OTTO_METRICS")
    line = proc.stdout.strip()
    if metrics_path:
        pathlib.Path(metrics_path).write_text(line + "\n", encoding="utf-8")
    print(line)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
