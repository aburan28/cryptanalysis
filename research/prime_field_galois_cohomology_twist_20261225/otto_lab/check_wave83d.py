"""Pinned Otto certificate checker for Wave 83D (PRIME-GALOIS-COHOMOLOGY-WEIL-CHATELET-TWIST-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-galois-cohomology-twist/results.json.
2. All preregistered Panel 1 through Panel 4 integrity gates:
   - Panel 1A: 36/36 Generic (2(p+1)), Quartic j=1728 (4(p+1)), and Sextic j=0 (6(p+1)) twist laws.
   - Panel 1B: 24/24 active x-only smooth-twist PH verified solves (OLS < 0.25 << 0.50),
     96/96 matched W=16 <-1>-rho verified solves, 22b speedup >= 10x.
   - Panel 2: 3,360/3,360 psi homomorphism, anti-rationality, and disjointness across 28 curves,
     and 12/12 exact Lang sequence across small curves.
   - Panel 3: 28/28 Cohort S & 28/28 Cohort H coprimality, 28,000/28,000 RHS Legendre +1,
     all twist-observable AUCs in [0.493, 0.507], all MI_bc <= 0.0002 bits,
     and Cohort S/H m=2 S_3 density ratio in [0.97, 1.03] with 100% S_3=0 hit verification.
   - Panel 4: 28/28 active PH (OLS < 0.25), 112/112 Cohort S cold rho, 112/112 Cohort H cold rho
     (|Welch Z| < 2.0), 112/112 psi-lifted F_{p^2} rho with exact 1.0000x ec_ops parity and >= 3.0x fmul overhead.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/GaloisCohomologyTwistInvariance.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-galois-cohomology-twist" / "results.json"
    lean_path = study_dir / "lean" / "GaloisCohomologyTwistInvariance.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or GaloisCohomologyTwistInvariance.lean"}))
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
    p3 = d["panel3_summary"]
    p4 = d["panel4_summary"]

    aucs = [
        p3["cohort_s"]["auc_twist_curve_leg"],
        p3["cohort_s"]["auc_twist_x_smooth"],
        p3["cohort_s"]["auc_psi_fp2_norm"],
        p3["cohort_h"]["auc_twist_curve_leg"],
        p3["cohort_h"]["auc_twist_x_smooth"],
        p3["cohort_h"]["auc_psi_fp2_norm"],
    ]
    mis = [
        p3["cohort_s"]["mi_bc_twist_curve_leg"],
        p3["cohort_s"]["mi_bc_twist_x_smooth"],
        p3["cohort_s"]["mi_bc_psi_fp2_norm"],
        p3["cohort_h"]["mi_bc_twist_curve_leg"],
        p3["cohort_h"]["mi_bc_twist_x_smooth"],
        p3["cohort_h"]["mi_bc_psi_fp2_norm"],
    ]

    checks = [
        (p1["twist_law_primes"] == 36 and p1["generic_2twist_exact"] == 36, "p1a generic != 36/36"),
        (p1["quartic_4twist_exact"] == 36 and p1["sextic_6twist_exact"] == 36, "p1a quartic/sextic != 36/36"),
        (p1["active_curves"] == 24 and p1["active_ph_verified"] == 24, "p1b active PH != 24/24"),
        (p1["matched_rho_total"] == 96 and p1["matched_rho_verified"] == 96, "p1b rho != 96/96"),
        (p1["active_ph_ops30_ols"]["slope"] < 0.25, "p1b active PH slope >= 0.25"),
        (0.45 <= p1["matched_rho_ops30_ols"]["slope"] <= 0.56, "p1b matched rho slope outside [0.45, 0.56]"),
        (p1["mean_22b_ops30_speedup"] >= 10.0, "p1b 22b speedup < 10x"),
        (p2["psi_curves"] == 28 and p2["psi_total_pairs"] == 3360, "p2 psi pairs != 3360"),
        (p2["psi_hom_exact"] == 3360 and p2["psi_anti_rational_exact"] == 3360 and p2["psi_disjoint_exact"] == 3360, "p2 psi invariant mismatch"),
        (p2["lang_curves"] == 12 and p2["lang_exact_sequence_verified"] == 12, "p2 lang exact sequence != 12/12"),
        (p3["cohort_s_coprime"] == 28 and p3["cohort_h_coprime"] == 28, "p3 coprimality != 56/56"),
        (p3["total_cold_targets"] == 28000 and p3["rhs_legendre_plus_one_all"] == 28000, "p3 cold targets != 28000/28000"),
        (all(0.493 <= a <= 0.507 for a in aucs), f"p3 AUC outside [0.493, 0.507]: {aucs}"),
        (all(m <= 0.0002 for m in mis), f"p3 MI_bc > 0.0002: {mis}"),
        (p3["cohort_s"]["s3_hits"] == p3["cohort_s"]["s3_hits_verified"], "p3 cohort S S3 verify mismatch"),
        (p3["cohort_h"]["s3_hits"] == p3["cohort_h"]["s3_hits_verified"], "p3 cohort H S3 verify mismatch"),
        (0.97 <= p3["s3_density_ratio_s_over_h"] <= 1.03, "p3 S3 density ratio outside [0.97, 1.03]"),
        (p4["active_ph_verified"] == 28 and p4["active_ph_ops30_ols"]["slope"] < 0.25, "p4 active PH failed"),
        (p4["cold_rho_s_verified"] == 112 and p4["cold_rho_h_verified"] == 112, "p4 cold rho != 112/112"),
        (p4["twist_lift_fp2_verified"] == 112 and p4["exact_ec_ops_parity_solves"] == 112, "p4 psi-lift parity != 112/112"),
        (abs(p4["twist_lift_ec_ops_ratio"] - 1.0) < 1e-9, "p4 twist_lift_ec_ops_ratio != 1.0"),
        (p4["twist_lift_fmul_ratio"] >= 3.0, "p4 twist_lift_fmul_ratio < 3.0"),
        (abs(p4["cohort_s_vs_h_welch_z"]) < 2.0, "p4 cohort S vs H Welch |Z| >= 2.0"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--")
        and "zero sorry" not in ln.lower()
        and "0 sorry" not in ln.lower()
        and "standard axioms" not in ln.lower()
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 105 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 83D verified: 36/36 H^1 twist laws, 24/24 active PH (slope {p1['active_ph_ops30_ols']['slope']:.4f} vs rho {p1['matched_rho_ops30_ols']['slope']:.4f}, 22b {p1['mean_22b_ops30_speedup']:.1f}x), "
                    f"3360/3360 psi & 12/12 Lang, 56/56 coprime & 28000 targets (S3 ratio {p3['s3_density_ratio_s_over_h']:.4f}), "
                    f"336/336 P4 rho (lift ec=1.0000x, fmul={p4['twist_lift_fmul_ratio']:.2f}x), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
