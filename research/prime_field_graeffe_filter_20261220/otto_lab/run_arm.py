#!/usr/bin/env python3
import os
import subprocess
import sys

def main():
    arm = sys.argv[1]
    seed = os.environ["OTTO_SEED"]
    metrics_path = os.environ["OTTO_METRICS"]
    bin_path = os.path.abspath(
        os.path.join(os.path.dirname(__file__), "..", "native", "target", "release", "graeffe-filter")
    )
    out = subprocess.check_output(
        [bin_path, "--otto", "--arm", arm, "--seed", seed],
        text=True,
    ).strip()
    with open(metrics_path, "w", encoding="utf-8") as fh:
        fh.write(out + "\n")
    print(out)

if __name__ == "__main__":
    main()
