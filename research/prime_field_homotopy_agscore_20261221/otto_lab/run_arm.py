#!/usr/bin/env python3
"""Otto arm runner invoking the standalone Rust binary `homotopy-agscore`."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

LAB_DIR = Path(__file__).resolve().parent
EXP_DIR = LAB_DIR.parent
NATIVE_DIR = EXP_DIR / "native"
RELEASE_BIN = NATIVE_DIR / "target" / "release" / "homotopy-agscore"


def _augmented_env() -> dict[str, str]:
    home = os.path.expanduser("~")
    extra = ":".join(
        [
            f"{home}/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin",
            f"{home}/.elan/bin",
            f"{home}/.local/bin",
        ]
    )
    env = dict(os.environ)
    env["PATH"] = f"{extra}:{env.get('PATH', '')}"
    return env


def main() -> int:
    if len(sys.argv) != 2:
        print("usage: run_arm.py <arm_name>", file=sys.stderr)
        return 2
    arm = sys.argv[1]
    seed = int(os.environ["OTTO_SEED"])
    metrics_path = os.environ["OTTO_METRICS"]
    env = _augmented_env()

    if RELEASE_BIN.is_file() and os.access(RELEASE_BIN, os.X_OK):
        proc = subprocess.run(
            [str(RELEASE_BIN), "--otto-arm", arm, "--otto-seed", str(seed)],
            capture_output=True,
            text=True,
            env=env,
            check=True,
        )
        raw_out = proc.stdout.strip()
    else:
        with tempfile.TemporaryDirectory(prefix="otto-homotopy-agscore-") as tmp:
            build_env = dict(env, CARGO_TARGET_DIR=tmp)
            subprocess.run(
                [
                    "cargo",
                    "build",
                    "--release",
                    "--manifest-path",
                    str(NATIVE_DIR / "Cargo.toml"),
                ],
                capture_output=True,
                text=True,
                env=build_env,
                check=True,
            )
            built_bin = Path(tmp) / "release" / "homotopy-agscore"
            proc = subprocess.run(
                [str(built_bin), "--otto-arm", arm, "--otto-seed", str(seed)],
                capture_output=True,
                text=True,
                env=env,
                check=True,
            )
            raw_out = proc.stdout.strip()

    metrics = json.loads(raw_out)
    Path(metrics_path).write_text(json.dumps(metrics, sort_keys=True) + "\n", encoding="utf-8")
    print(raw_out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
