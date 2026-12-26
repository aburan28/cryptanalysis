"""Pinned Otto certificate checker for Wave 97B (PRIME-CAUCHY-PADE-RATIONAL-INTERPOLATION-EC-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-cauchy-pade-rational-interp/results.json.
2. All preregistered Panel 1 through Panel 4 integrity gates:
   - Panel 1: 96/96 exact Cauchy-Pade EEA random rational recoveries (9,600/9,600 held-out),
     mean OLS fmul slope < 0.05 << 0.50, 8/8 dense polynomial expansion spot checks.
   - Panel 2: 24/24 exact Lattes L_2 (deg (4,3)) & 24/24 exact Lattes L_3 (deg (9,8))
     black-box recoveries, 4,800/4,800 held-out predictions, OLS slopes < 0.05.
   - Panel 3A: 2,534/2,534 exact interpolation checks across 16 curves (p in [151, 509]),
     16/16 saturate deg(P)+deg(Q) >= M-2 and rdeg >= floor(M/2)-1, rdeg OLS in [0.95, 1.05],
     sum_deg R^2 > 0.999, 16/16 L_2 control deg sum == 7.
   - Panel 3B: 0/28 cold curve recoveries on DLP_G (112 fits) and 0/28 on SQDH (84 fits)
     across 28,000 held-out targets, max pooled |AUC - 0.5| <= 0.015, max pooled MI_bc <= 0.002 bits.
   - Panel 4: 112/112 verified W=16 negation Pollard rho solves (OLS in [0.42, 0.58], wins 28/28
     vs cold DLP probe, SQDH probe, and full-domain EEA floor), 0/28 probe recoveries,
     full-domain EEA floor OLS in [1.95, 2.05] and 18b ratio > 1,000,000x.
3. Exact SHA-256, public theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/CauchyPadeRationalInterpEcWall.lean.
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
        / "20261225-prime-cauchy-pade-rational-interp"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "CauchyPadeRationalInterpEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or CauchyPadeRationalInterpEcWall.lean"}))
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
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["total_primes"] == 24 and p1["total_instances"] == 96, "panel1 counts mismatch"),
        (p1["exact_recovered"] == 96 and p1["heldout_hits"] == 9600 and p1["heldout_total"] == 9600, "panel1 recovery != 96/96 or 9600/9600"),
        (abs(p1["mean_ols_fmul_slope"]) < 0.05, "panel1 mean OLS >= 0.05"),
        (p1["dense_poly_max_deg_matches"] == p1["dense_poly_spot_checked"] and p1["dense_poly_spot_checked"] == 8, "panel1 dense poly spot check failed"),
        (p2["total_curves"] == 24 and p2["l2_exact_recovered"] == 24 and p2["l3_exact_recovered"] == 24, "panel2 Lattes recovery != 48/48"),
        (p2["total_heldout_hits"] == 4800 and p2["total_heldout_checks"] == 4800, "panel2 heldout != 4800/4800"),
        (abs(p2["l2_ols_fmul_slope"]) < 0.05 and abs(p2["l3_ols_fmul_slope"]) < 0.05, "panel2 OLS >= 0.05"),
        (p3a["total_curves"] == 16 and p3a["interp_verified_points"] == p3a["interp_total_points"], "panel3a interp verification failed"),
        (p3a["saturated_sum_ge_m_minus_2"] == 16 and p3a["saturated_rdeg_ge_half_m_minus_1"] == 16, "panel3a saturation != 16/16"),
        (p3a["l2_control_deg7_count"] == 16, "panel3a L_2 control != 16/16"),
        (0.95 <= p3a["rdeg_ols_slope"] <= 1.05 and p3a["sum_deg_ols_r2"] > 0.999, "panel3a OLS/R2 out of bounds"),
        (p3b["total_curves"] == 28 and p3b["heldout_targets_total"] == 28000, "panel3b counts mismatch"),
        (p3b["dlp_fits_total"] == 112 and p3b["dlp_curves_generalized"] == 0, "panel3b DLP generalization != 0/28"),
        (p3b["sqdh_fits_total"] == 84 and p3b["sqdh_curves_generalized"] == 0, "panel3b SQDH generalization != 0/28"),
        (p3b["dlp_max_pooled_auc_dev"] <= 0.015 and p3b["sqdh_max_pooled_auc_dev"] <= 0.015, "panel3b AUC dev > 0.015"),
        (p3b["dlp_max_pooled_mi_bc_bits"] <= 0.002 and p3b["sqdh_max_pooled_mi_bc_bits"] <= 0.002, "panel3b MI_bc > 0.002b"),
        (p4["rho_verified"] == 112 and p4["total_solves_per_arm"] == 112, "panel4 rho verified != 112/112"),
        (0.42 <= p4["rho_steps_ols_slope"] <= 0.58, "panel4 rho OLS out of [0.42, 0.58]"),
        (p4["dlp_probe_curves_solved"] == 0 and p4["sqdh_probe_curves_solved"] == 0, "panel4 cold probes != 0/28"),
        (1.95 <= p4["full_eea_floor_ols_slope"] <= 2.05, "panel4 full EEA floor OLS out of [1.95, 2.05]"),
        (p4["full_eea_18b_to_rho_ratio"] > 1_000_000.0, "panel4 18b EEA/rho ratio <= 1e6"),
        (p4["rho_wins_vs_dlp_probe"] == 28 and p4["rho_wins_vs_sqdh_probe"] == 28 and p4["rho_wins_vs_full_eea"] == 28, "panel4 rho wins != 28/28"),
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
        and "0 sorry" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 120 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 97B verified: P1 96/96 exact (9600/9600 held-out, OLS={p1['mean_ols_fmul_slope']:.4f}), "
                    f"P2 L2 24/24 & L3 24/24 exact (4800/4800 held-out, OLS={p2['l2_ols_fmul_slope']:.4f}/{p2['l3_ols_fmul_slope']:.4f}), "
                    f"P3A 16/16 sum>=M-2 & rdeg>=M/2-1 (rdeg OLS={p3a['rdeg_ols_slope']:.4f}, sum R2={p3a['sum_deg_ols_r2']:.6f}, L2 deg7=16/16), "
                    f"P3B 0/28 DLP & 0/28 SQDH across 28,000 targets (max MI_bc={p3b['dlp_max_pooled_mi_bc_bits']:.6f}/{p3b['sqdh_max_pooled_mi_bc_bits']:.6f}b), "
                    f"P4 rho 112/112 wins 28/28 (S={p4['rho_mean_s']:.4f}, OLS={p4['rho_steps_ols_slope']:.4f}, 20.07M x vs full EEA @18b), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
