#!/usr/bin/env python3
"""Deterministic Otto arm runner for BANDED-2CORE-COLG-PIVOT-20261221.

Reads OTTO_ARM, OTTO_SEED, and OTTO_METRICS from the environment, invokes the
zero-dependency Rust binary `banded-2core-colg otto-arm`, and writes integer
metrics JSON to OTTO_METRICS.
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys

LAB_DIR = Path(__file__).resolve().parent
EXP_DIR = LAB_DIR.parent
NATIVE_DIR = EXP_DIR / "native"
SEEDS_PATH = EXP_DIR / "SEEDS.json"


def ensure_binary() -> Path:
    direct = NATIVE_DIR / "target" / "release" / "banded-2core-colg"
    if direct.is_file() and os.access(direct, os.X_OK):
        return direct
    fallback_target = Path("/tmp/banded-2core-colg-otto-target")
    env = dict(os.environ)
    cargo = Path.home() / ".rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin/cargo"
    rustc_bin = str(cargo.parent)
    env["PATH"] = f"{rustc_bin}:{env.get('PATH', '')}"
    subprocess.run(
        [
            str(cargo if cargo.is_file() else "cargo"),
            "build",
            "--release",
            "--manifest-path",
            str(NATIVE_DIR / "Cargo.toml"),
            "--target-dir",
            str(fallback_target),
        ],
        check=True,
        env=env,
        capture_output=True,
    )
    return fallback_target / "release" / "banded-2core-colg"


def main() -> int:
    arm = os.environ["OTTO_ARM"]
    seed_idx = int(os.environ["OTTO_SEED"])
    metrics_out = Path(os.environ["OTTO_METRICS"])

    seeds_doc = json.loads(SEEDS_PATH.read_text(encoding="utf-8"))
    if arm in ("streaming_2core", "full_saturation"):
        actual_seed = seeds_doc["part_a_grid"]["stream_seeds"][seed_idx]
        cmd_args = ["otto-arm", "--arm", arm, "--seed", str(actual_seed), "--fb-size", "1024", "--p", "16411", "--m", "3"]
    elif arm == "aa_full_saturation":
        actual_seed = seeds_doc["part_a_grid"]["aa_control_seeds"][seed_idx]
        cmd_args = ["otto-arm", "--arm", "aa_full_saturation", "--seed", str(actual_seed), "--fb-size", "1024", "--p", "16411", "--m", "3"]
    elif arm in ("pollard_rho", "known_rhs_handle", "windowed_w8"):
        actual_seed = seeds_doc["part_b_grid"]["challenge_seeds"][seed_idx]
        cmd_args = ["otto-arm", "--arm", arm, "--seed", str(actual_seed), "--fb-size", "256", "--p", "1048583"]
    elif arm == "aa_pollard_rho":
        # Disjoint challenge seed offset for A/A negative control on Pollard rho
        actual_seed = seeds_doc["part_b_grid"]["challenge_seeds"][seed_idx] + 100000
        cmd_args = ["otto-arm", "--arm", "aa_pollard_rho", "--seed", str(actual_seed), "--fb-size", "256", "--p", "1048583"]
    else:
        raise ValueError(f"Unknown OTTO_ARM: {arm}")

    binary = ensure_binary()
    proc = subprocess.run([str(binary), *cmd_args], check=True, capture_output=True, text=True)
    data = json.loads(proc.stdout.strip())
    metrics_out.write_text(json.dumps(data, sort_keys=True) + "\n", encoding="utf-8")
    sys.stdout.write(proc.stdout)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
