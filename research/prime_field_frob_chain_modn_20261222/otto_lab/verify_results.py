#!/usr/bin/env python3
import csv, json, sys
from pathlib import Path

root = Path(__file__).resolve().parent.parent
summary = json.loads((root / "results-summary.json").read_text())
assert summary["total_runs"] == 720, f"expected 720 runs, got {summary['total_runs']}"
assert summary["total_rc_ok"] == 720, f"expected 720 rc=0, got {summary['total_rc_ok']}"

# Verify exact frob == flat agreement on all 240 instances and exact 13 repeated-root mismatches
by_key = {}
with (root / "cells.csv").open() as f:
    for r in csv.DictReader(f):
        k = (int(r["p"]), int(r["m"]), int(r["k"]), int(r["target_idx"]), r["kind"], int(r["target"]))
        by_key.setdefault(k, {})[r["arm"]] = r["msolve_sat"] == "true"

assert len(by_key) == 240, f"expected 240 instances, got {len(by_key)}"
mismatches = 0
for k, arms in by_key.items():
    assert arms["frob_chain_mod_n"] == arms["flat_sym_poly"], f"frob != flat on {k}"
    if arms["frob_chain_mod_n"] != arms["point_level_chain"]:
        mismatches += 1
assert mismatches == 13, f"expected 13 repeated-root mismatches, got {mismatches}"

f = summary["falsifier"]
assert f["passed"] is False, "expected falsifier passed=False"
assert f["pass_vs_flat"] is False, "expected pass_vs_flat=False"
assert f["pass_vs_point"] is True, "expected pass_vs_point=True"
assert f["m3_k5_ratio_vs_flat"] > 5.0
assert f["m3_k5_ratio_vs_point"] < 0.1

print(json.dumps({
    "ok": True,
    "score": round(f["m3_k5_ratio_vs_flat"], 6),
    "total_runs": 720,
    "frob_eq_flat": 240,
    "repeated_root_mismatches": mismatches,
    "falsifier_passed": False
}))
