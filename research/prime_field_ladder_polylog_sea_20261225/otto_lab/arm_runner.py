#!/usr/bin/env python3
"""Otto arm runner for Wave 48A Panel 1 (IDEA-111): matched W=16 Pollard kangaroo vs msolve F4."""
import os
import subprocess
import sys

BIN = "/tmp/plps_target/release/prime_ladder_polylog_sea"

def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ("baseline", "treatment"):
        sys.exit("usage: arm_runner.py <baseline|treatment>")
    arm = sys.argv[1]
    res = subprocess.run([BIN, "--otto-arm", arm], env=os.environ.copy(), check=False)
    sys.exit(res.returncode)

if __name__ == "__main__":
    main()
