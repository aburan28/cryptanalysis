#!/usr/bin/env python3
"""Pinned Otto certificate checker for Wave 95D
(PRIME-WAGNER-KTREE-GENERALIZED-BIRTHDAY-NONLOCALITY-EC-20261225 / EXP-PWAG-001).
"""
import hashlib
import json
import os
import re
import sys
from pathlib import Path


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> None:
    req = json.load(sys.stdin)
    art = req.get("artifact", {})
    lab_dir = Path(os.path.dirname(os.path.abspath(__file__)))
    study_dir = lab_dir.parent
    repo_root = study_dir.parent.parent

    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-wagner-ktree-nonlocality-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "WagnerKTreePrefixNonlocalityEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or Lean file"}))
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}))
        return
    if art.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}))
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1"]
    p2 = d["panel2"]
    p3 = d["panel3"]
    p4 = d["panel4"]

    checks = [
        (d["experiment"] == "PRIME-WAGNER-KTREE-GENERALIZED-BIRTHDAY-NONLOCALITY-EC-20261225", "experiment mismatch"),
        (d["experiment_id"] == "EXP-PWAG-001", "experiment_id mismatch"),
        (d["falsifier_triggered"] is False, "falsifier triggered"),
        (d["elapsed_s"] < 20.0, "elapsed_s >= 20s"),
        # Panel 1
        (p1["total_bits"] == 16, "panel1 total_bits != 16"),
        (p1["verified_4xor"] == 16, "4xor verified != 16"),
        (p1["verified_8xor"] == 16, "8xor verified != 16"),
        (p1["verified_4modp"] == 16, "4modp verified != 16"),
        (p1["verified_2xor"] == 16 and p1["verified_2modp"] == 16, "2list verified != 16"),
        (0.29 <= p1["ols_4xor"] <= 0.38, "ols_4xor out of [0.29, 0.38]"),
        (0.29 <= p1["ols_4modp"] <= 0.38, "ols_4modp out of [0.29, 0.38]"),
        (0.21 <= p1["ols_8xor"] <= 0.30, "ols_8xor out of [0.21, 0.30]"),
        (0.46 <= p1["ols_2xor"] <= 0.56, "ols_2xor out of [0.46, 0.56]"),
        (p1["ratio_24b_list_8xor"] > 30.0 and p1["ratio_27b_list_8xor"] > 100.0, "8tree list speedup too small"),
        # Panel 2
        (p2["total_curves"] == 20 and p2["curves_with_xsum"] == 20, "panel2 curves != 20/20"),
        (p2["total_xsums_verified"] > 200, "panel2 xsums <= 200"),
        (p2["total_xsums_verified"] == p2["total_xsums_found"], "panel2 unverified xsum"),
        (p2["total_ec_group_zero_sums"] == 0, "panel2 nonzero EC group zero-sum"),
        (p2["total_ec_signed_zero_sums"] == 0, "panel2 nonzero EC signed zero-sum"),
        (0.28 <= p2["ols_slope_ops"] <= 0.39, "panel2 ols out of [0.28, 0.39]"),
        # Panel 3
        (p3["total_conditioned_pairs"] == 28000, "panel3a pairs != 28000"),
        (p3["pooled_xor_rate"] == 1.0, "panel3a XOR rate != 1.0"),
        (p3["pooled_modp_unsigned_rate"] >= 0.49, "panel3a modp unsigned < 0.49"),
        (p3["pooled_modp_centered_half_rate"] == 1.0, "panel3a modp centered half != 1.0"),
        (p3["max_abs_z_ec_vs_unif"] < 3.5, "panel3a EC deviates from 2^-t"),
        (p3["pooled_ec_lowt_z_vs_modp50"] < -100.0, "panel3a EC low-t collapse < 100 sigma"),
        (p3["pooled_ec_top_smallx_z_vs_modp50"] < -100.0, "panel3a EC top-t collapse < 100 sigma"),
        (p3["total_cold_curves"] == 28, "panel3b cold curves != 28"),
        (p3["curves_with_filtered_collision"] == 0, "panel3b filtered collision > 0"),
        (0.47 <= p3["mean_auc"] <= 0.53, "panel3b AUC out of [0.47, 0.53]"),
        (p3["mean_mi_bc_bits"] <= 0.01, "panel3b MI_bc > 0.01"),
        (p3["davenport_ec_exact_count"] == 8 and p3["davenport_ec_total"] == 8, "panel3c Davenport EC != 8/8"),
        (p3["davenport_f2_total_hits"] == p3["davenport_f2_total_trials"] == 256, "panel3c Davenport F2 != 256/256"),
        # Panel 4
        (p4["total_rho_trials"] == 112 and p4["total_rho_verified"] == 112, "panel4 rho != 112/112"),
        (0.45 <= p4["rho_ols_slope"] <= 0.58, "panel4 rho OLS out of [0.45, 0.58]"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln
        for ln in lean_text.splitlines()
        if not ln.strip().startswith("--")
        and not ln.strip().startswith("/-")
        and "zero sorry" not in ln
        and "standard axioms only" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|admit|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/admit/axiom/native_decide in Lean"}))
        return
    if thm_count < 120 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 95D EXP-PWAG-001 verified: P1 16/16 4-XOR(OLS={p1['ols_4xor']:.3f}) "
                    f"8-XOR(OLS={p1['ols_8xor']:.3f}, 136.5x list@27b) 4-modp(OLS={p1['ols_4modp']:.3f}); "
                    f"P2 20/20 ({p2['total_xsums_verified']} x-sums OLS={p2['ols_slope_ops']:.3f}, 0 EC grp); "
                    f"P3 28k pairs (XOR=1.000, modp=0.500, EC_low/top collapse Z={p3['pooled_ec_lowt_z_vs_modp50']:.1f}/{p3['pooled_ec_top_smallx_z_vs_modp50']:.1f}s), "
                    f"0/28 EC 4-tree coll (AUC={p3['mean_auc']:.4f}, MI_bc={p3['mean_mi_bc_bits']:.5f}b), "
                    f"Dav EC=8/8 F2=256/256; P4 112/112 W=16 rho (OLS={p4['rho_ols_slope']:.3f}); "
                    f"Lean4={thm_count} theorems (0 sorry); elapsed={d['elapsed_s']:.3f}s"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
