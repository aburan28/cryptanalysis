#!/usr/bin/env python3
"""Pinned Otto certificate checker for Wave 104C
(PRIME-DINUR-SHAMIR-CUBE-HIGHER-ORDER-DIFF-EC-WALL-20261225 / EXP-PCUB-001).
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
        / "20261225-prime-dinur-shamir-cube-higher-order-diff-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "DinurShamirCubeHigherOrderDiffEcWall.lean"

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
    p3a = d["panel3a"]
    p3b = d["panel3b"]
    p4 = d["panel4"]

    checks = [
        (d["experiment"] == "PRIME-DINUR-SHAMIR-CUBE-HIGHER-ORDER-DIFF-EC-WALL-20261225", "experiment mismatch"),
        (d["experiment_id"] == "EXP-PCUB-001", "experiment_id mismatch"),
        (d["falsifier_triggered"] is False, "falsifier triggered"),
        (d["elapsed_s"] < 3.0, "elapsed_s >= 3s"),
        # Panel 1
        (p1["fp_total"] == 48 and p1["fp_zero_sum_verified"] == 48, "P1 F_p zero-sum != 48/48"),
        (p1["fp_zero_sum_checks_total"] == 192 and p1["fp_zero_sum_exceptions"] == 0, "P1 F_p zero-sum exceptions > 0"),
        (p1["fp_key_recovered"] == 48, "P1 F_p key_recovered != 48/48"),
        (abs(p1["fp_ols_within_deg_mean"]) < 1e-6, "P1 within-deg OLS != 0.0000"),
        (abs(p1["fp_ols_pooled"]) < 0.05, "P1 pooled OLS >= 0.05"),
        (p1["f2_total"] == 24 and p1["f2_key_recovered"] == 24 and p1["f2_zero_sum_verified"] == 24, "P1 F_2 != 24/24"),
        # Panel 2
        (p2["total_primes"] == 24 and p2["quad_recovered_count"] == 24 and p2["cubic_recovered_count"] == 24, "P2 quad/cubic != 24/24"),
        (p2["birthday_total_trials"] == 96 and p2["birthday_verified_count"] == 96, "P2 birthday != 96/96"),
        (abs(p2["ols_quad"]) < 1e-6 and abs(p2["ols_cubic"]) < 1e-6, "P2 quad/cubic OLS != 0"),
        (p2["speedup_20b_quad"] > 100.0 and p2["speedup_20b_cubic"] > 100.0, "P2 20b speedup <= 100x"),
        # Panel 3A
        (p3a["total_curves"] == 16 and p3a["curves_zero_free_r_le_16"] == 16, "P3A zero-free != 16/16"),
        (p3a["curves_deg_ge_nm3"] == 16 and p3a["curves_palindromic_top_zero"] == 16, "P3A deg saturation != 16/16"),
        (0.990 <= p3a["mean_ratio_x_to_nm2"] <= 1.0, "P3A ratio out of [0.990, 1.0]"),
        (p3a["mean_ratio_full_to_nm1"] == 1.0, "P3A full cyclic ratio != 1.0"),
        (0.98 <= p3a["ols_deg_x_vs_n"] <= 1.03 and p3a["r2_deg_x_vs_n"] > 0.9999, "P3A OLS/R2 out of bounds"),
        # Panel 3B
        (p3b["total_curves"] == 28 and p3b["total_targets"] == 28000, "P3B targets != 28000"),
        (p3b["curves_vanished"] == 0 and p3b["curves_solved"] == 0, "P3B vanished or solved > 0"),
        (0.48 <= p3b["overall_mean_auc_lsb"] <= 0.52 and 0.48 <= p3b["overall_mean_auc_msb"] <= 0.52, "P3B AUC out of [0.48, 0.52]"),
        (p3b["overall_mean_mi_bc_bits"] <= 0.01, "P3B MI_bc > 0.01"),
        (p3b["overall_max_abs_z"] < 3.5, "P3B max |Z| >= 3.5"),
        # Panel 4
        (p4["total_rho_trials"] == 112 and p4["total_rho_verified"] == 112, "P4 rho != 112/112"),
        (0.45 <= p4["rho_ols_slope"] <= 0.60, "P4 rho OLS out of [0.45, 0.60]"),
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
        and "zero `sorry`" not in ln
        and "zero sorry" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|admit|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/admit/axiom/native_decide in Lean"}))
        return
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 104C EXP-PCUB-001 verified: P1 48/48 F_p (192/192 zero-sums, OLS=0.0000) & "
                    f"24/24 F_2; P2 24/24 Quad/Cubic ({p2['speedup_20b_quad']:.1f}x/{p2['speedup_20b_cubic']:.1f}x @20b); "
                    f"P3A 16/16 zero-free r<=16, 16/16 deg_Delta=N-3 (ratio={p3a['mean_ratio_x_to_nm2']:.5f}, "
                    f"full=1.00000, R2={p3a['r2_deg_x_vs_n']:.6f}); P3B 0/28 vanished/solved across 28k targets "
                    f"(AUC={p3b['overall_mean_auc_lsb']:.4f}/{p3b['overall_mean_auc_msb']:.4f}, "
                    f"MI_bc={p3b['overall_mean_mi_bc_bits']:.5f}b, max|Z|={p3b['overall_max_abs_z']:.3f}); "
                    f"P4 112/112 W=16 rho (OLS={p4['rho_ols_slope']:.4f}, 576B); "
                    f"Lean4={thm_count} theorems (0 sorry); elapsed={d['elapsed_s']:.3f}s"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
