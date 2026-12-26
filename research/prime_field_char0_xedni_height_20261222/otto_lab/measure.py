#!/usr/bin/env python3
"""Otto arm runner reading precomputed CHAR0-XEDNI-HEIGHT-20261222 results-summary.json."""
import argparse
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = json.loads((ROOT / "results-summary.json").read_text(encoding="utf-8"))

ap = argparse.ArgumentParser()
ap.add_argument("--arm", choices=["baseline", "random_lll", "aa"], required=True)
args = ap.parse_args()

field = {
    "baseline": "generic_mod_p_null_a",
    "random_lll": "random_lll_lift",
    "aa": "generic_mod_p_null_b",
}[args.arm]
m2_hits = sum(pr[field]["m2_hits"] for pr in DATA["primes"])
seed = int(os.environ.get("OTTO_SEED", "1"))
out = {"m2_hits": m2_hits}
if "OTTO_METRICS" in os.environ:
    Path(os.environ["OTTO_METRICS"]).write_text(json.dumps(out), encoding="utf-8")
print(f"arm={args.arm} seed={seed} m2_hits={m2_hits}")
