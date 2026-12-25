#!/usr/bin/env python3
"""Otto arm emitter: reads frozen results-summary.json and writes OTTO_METRICS JSON."""
import argparse
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SUMMARY = json.loads((ROOT / "results-summary.json").read_text())

parser = argparse.ArgumentParser()
parser.add_argument("--arm", required=True)
args, _unknown = parser.parse_known_args()

def row(curve_id, m, arm):
    for r in SUMMARY["primary_results"]:
        if r["curve_id"] == curve_id and r["m"] == m and r["arm"] == arm:
            return r
    raise KeyError((curve_id, m, arm))

if args.arm == "aa":
    base_val = row("p4194319", 2, "full_only_2core")["mean_total_charged"]
    aa_diff = SUMMARY["controls"]["aa_mismatches"]
    metrics = {
        "p4194319_m2_total_charged": int(round(base_val)) + int(aa_diff),
        "p4194319_m2_vs_rho_ppm": 1000000,
    }
else:
    r = row("p4194319", 2, args.arm)
    rho = row("p4194319", 2, "cyclefree_pollard_rho")
    metrics = {
        "p4194319_m2_total_charged": int(round(r["mean_total_charged"])),
        "p4194319_m2_vs_rho_ppm": int(round(1e6 * r["mean_total_charged"] / rho["mean_total_charged"])),
    }

out_path = os.environ.get("OTTO_METRICS")
if out_path:
    Path(out_path).write_text(json.dumps(metrics, indent=2) + "\n")
print(json.dumps(metrics))
