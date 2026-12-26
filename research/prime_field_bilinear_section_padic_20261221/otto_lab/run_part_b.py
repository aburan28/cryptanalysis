#!/usr/bin/env python3
"""Otto Hypothesis 2 instrument wrapper for Part B (ordinary F_p Cartier degree audit)."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

LAB = Path(__file__).resolve().parent
CRATE = LAB.parent / "native"
BIN = CRATE / "target" / "release" / "bilinear-padic-audit"


def main() -> int:
    if len(sys.argv) != 2:
        sys.stderr.write("usage: run_part_b.py <arm>\n")
        return 2
    arm = sys.argv[1]
    env = dict(os.environ)
    home = os.path.expanduser("~")
    extra_paths = [
        f"{home}/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin",
        f"{home}/.elan/bin",
        f"{home}/.local/bin",
    ]
    env["PATH"] = ":".join(extra_paths + [env.get("PATH", "")])
    if not BIN.is_file():
        subprocess.run(
            ["cargo", "build", "--quiet", "--release", "--manifest-path", str(CRATE / "Cargo.toml")],
            env=env,
            check=True,
        )
    proc = subprocess.run([str(BIN), "--otto-part-b", "--arm", arm], env=env)
    return proc.returncode


if __name__ == "__main__":
    raise SystemExit(main())
