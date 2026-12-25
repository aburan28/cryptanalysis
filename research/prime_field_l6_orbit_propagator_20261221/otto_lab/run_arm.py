#!/usr/bin/env python3
"""Otto pinned runner for L6-ORBIT-PROPAGATOR-20261221."""
from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys


def resolve_binary(lab_dir: Path) -> Path:
    native_dir = (lab_dir.parent / "native").resolve()
    local_bin = native_dir / "target" / "release" / "prime-l6-orbit-propagator"
    if local_bin.is_file() and os.access(local_bin, os.X_OK):
        return local_bin

    tmp_target = Path("/tmp/l6-orbit-otto-target")
    cached_bin = tmp_target / "release" / "prime-l6-orbit-propagator"
    cargo_candidates = [
        Path.home()
        / ".rustup"
        / "toolchains"
        / "1.98.0-x86_64-unknown-linux-gnu"
        / "bin"
        / "cargo",
        Path("cargo"),
    ]
    cargo = next((str(c) for c in cargo_candidates if Path(c).is_file()), "cargo")
    env = dict(os.environ)
    rust_bin = str(
        Path.home()
        / ".rustup"
        / "toolchains"
        / "1.98.0-x86_64-unknown-linux-gnu"
        / "bin"
    )
    env["PATH"] = f"{rust_bin}:{env.get('PATH', '')}"
    subprocess.run(
        [
            cargo,
            "build",
            "--release",
            "--manifest-path",
            str(native_dir / "Cargo.toml"),
            "--target-dir",
            str(tmp_target),
        ],
        env=env,
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
    )
    return cached_bin


def main() -> int:
    arm = sys.argv[1] if len(sys.argv) > 1 else os.environ["OTTO_ARM"]
    seed = int(os.environ.get("OTTO_SEED", "1"))
    lab_dir = Path(__file__).resolve().parent
    binary = resolve_binary(lab_dir)

    proc = subprocess.run(
        [str(binary), "--otto-arm", arm, "--otto-seed", str(seed)],
        capture_output=True,
        text=True,
        check=True,
    )
    metrics = json.loads(proc.stdout.strip())
    metrics_path = os.environ.get("OTTO_METRICS")
    if metrics_path:
        Path(metrics_path).write_text(
            json.dumps(metrics, sort_keys=True, separators=(",", ":")) + "\n",
            encoding="utf-8",
        )
    sys.stdout.write(json.dumps(metrics, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
