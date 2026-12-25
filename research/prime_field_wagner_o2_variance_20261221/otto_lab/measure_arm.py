#!/usr/bin/env python3
"""Emit integer-scaled metrics from results-summary.json for Otto."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SUMMARY = ROOT / "results-summary.json"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", required=True, choices=["baseline", "aa", "public_x_high_bits", "planted"])
    args = ap.parse_args()

    seed = int(os.environ.get("OTTO_SEED", "1"))
    data = json.loads(SUMMARY.read_text(encoding="utf-8"))
    by_key = {(r["filter"], r["p"], r["m"]): r for r in data["variance_results"]}

    if args.arm == "baseline":
        row = by_key[("uniform_random_null", 262147, 16)]
    elif args.arm == "aa":
        row = by_key[("uniform_random_null", 65537, 16)]
    elif args.arm == "public_x_high_bits":
        row = by_key[("x_high_bits", 262147, 16)]
    else:
        row = by_key[("planted_log_mod_M_control", 262147, 16)]

    # Shift W_eff by +1.0 so baseline is strictly positive (~1,000,000 ppm)
    w_plus1_ppm = int(round((row["w_cond_unb_eff"] + 1.0) * 1_000_000))
    metrics = {"w_plus1_ppm": w_plus1_ppm}
    metrics_path = os.environ.get("OTTO_METRICS")
    if metrics_path:
        Path(metrics_path).write_text(json.dumps(metrics, sort_keys=True), encoding="utf-8")
    print(f"seed={seed} arm={args.arm} w_plus1_ppm={w_plus1_ppm}")


if __name__ == "__main__":
    main()
