#!/usr/bin/env python3
"""Pinned Otto certificate verifier for Wave 49C (PRIME-HARD-WEAK-GLUING-20261225).

Reads JSON on stdin: {"params": {...}, "artifact": {...}} and exits 0 with JSON {"ok": true, ...}
when all positive controls and obstruction invariants in results/summary.json and the panel CSVs hold.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import sys


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def main() -> int:
    req = json.load(sys.stdin)
    art = req.get("artifact", {})
    lab_dir = os.path.dirname(os.path.abspath(__file__))
    study_dir = os.path.dirname(lab_dir)
    res_dir = os.path.join(study_dir, "results")
    summary_path = os.path.join(res_dir, "summary.json")
    if not os.path.isfile(summary_path):
        print(json.dumps({"status": "reject", "detail": "missing results/summary.json"}))
        return 0

    actual_sha = sha256_file(summary_path)
    expected_sha = art.get("summary_sha256")
    if expected_sha and actual_sha != expected_sha:
        print(json.dumps({"status": "reject", "detail": f"sha256 mismatch: {actual_sha} != {expected_sha}"}))
        return 0

    with open(summary_path) as f:
        s = json.load(f)

    p1 = s["panel1"]
    p2 = s["panel2"]
    p3 = s["panel3"]
    p4c = s["panel4_conservation"]
    p4e = s["panel4_e2e"]

    checks = {
        "panel1_pairs_ge_24": p1["total_pairs"] >= 24 and p1["smooth_pass"] == p1["total_pairs"],
        "panel1_hom_100pct": p1["hom_trials"] >= 2000 and p1["hom_pass"] == p1["hom_trials"] and p1["dual_pass"] == p1["hom_trials"],
        "panel1_anom_2torsion_obstruction": p1["anom_rational_2torsion_obstruction_confirmed"] == p1["anom_rational_2torsion_obstruction_checked"] and p1["anom_rational_2torsion_obstruction_checked"] >= 14,
        "panel2_aux_control_100pct": p2["total_samples"] >= 1000 and p2["aux_1query_recoveries"] == p2["total_samples"],
        "panel2_hard_ell2_zero_100pct": p2["hard_ell2_zero_count"] == p2["total_samples"],
        "panel2_mi_zero": p2["max_linear_combo_mi_bits"] == 0.0,
        "panel3_mov_control_100pct": p3["total_samples"] >= 2000 and p3["mov_control_recoveries"] == p3["total_samples"],
        "panel3_hard_annih_100pct": p3["hard_annihilation_exact"] == p3["total_samples"] and p3["product_decomp_exact"] == p3["total_samples"],
        "panel3_shared_2torsion_trivial": p3["shared_2torsion_trivial"] == p3["shared_2torsion_total"] and p3["shared_2torsion_total"] > 0,
        "panel4_conservation_100k": p4c["total_smooth_divisors"] >= 100000 and p4c["forward_conservation_violations"] == 0,
        "panel4_conservation_ratios_le_1": p4c["anom_hit_rate_ratio"] <= 1.000001 and p4c["ss_hit_rate_ratio"] <= 1.000001,
        "panel4_e2e_100pct_verified": p4e["total_solves"] >= 200 and p4e["rho_verified"] == p4e["total_solves"] and p4e["coset_verified"] == p4e["total_solves"],
        "panel4_e2e_no_speedup": p4e["fmuls_ratio_coset_over_rho"] > 1.0 and p4e["ops_ratio_coset_over_rho"] > 1.0 and p4e["coset_alpha_ops"] >= 0.45,
    }

    # Cross-check E2E CSV row count matches summary.json
    e2e_csv = os.path.join(res_dir, "panel4_e2e.csv")
    with open(e2e_csv) as f:
        rows = list(csv.DictReader(f))
    checks["e2e_csv_row_parity"] = len(rows) == p4e["total_solves"]

    ok = all(checks.values())
    failed = [k for k, v in checks.items() if not v]
    print(json.dumps({
        "status": "accept" if ok else "reject",
        "detail": f"all {len(checks)} Wave 49C controls and obstruction invariants verified" if ok else f"failed: {failed}",
        "evidence": {"summary_sha256": actual_sha, "checks_passed": sum(checks.values()), "checks_total": len(checks)},
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
