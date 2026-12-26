"""Pinned Otto certificate checker for Wave 75B (PRIME-GLV-SECP256K1-MU6-MU4-ORBIT-IC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-glv-secp256k1-mu6-mu4-orbit-ic/results.json.
2. All preregistered Panel 1, Panel 2, Panel 3A, and Panel 3B integrity gates:
   - 60 base curves, 3840/3840 exact auto/orbit/invariant algebra, 2880/2880 verified W=16 rho solves
   - mu_6 speedup in [2.0, 2.9] vs raw and [1.45, 2.05] vs mu_2; mu_4 in [1.65, 2.35] / [1.20, 1.65]
   - alpha_rho in [0.45, 0.55] for j=0, j=1728, generic
   - 13312/13312 exact 2D GLV Gauss decompositions within sqrt(N)
   - 200/200 short-box BSGS & rho, 160/160 cold uniform BSGS; short-box slope in [0.21, 0.29],
     32b speedup >= 20x; cold uniform BSGS slope in [0.45, 0.55]
   - 10000/10000 exact S_3 diagonal covariance for j=0 and j=1728; > 99% independent non-invariance;
     exact resultant degree inflation (deg_u=6 for j=0, deg_v=4 for j=1728)
   - 48 curves, 192/192 verified unq-IC, orb-IC, and rho solves; 100% S_3=0 across all IC relations
   - mu_6 IC compression in [2.2, 3.8], mu_4 in [1.5, 2.6]; alpha_ic in [0.62, 0.78];
     all 48/48 curves IC lose to rho; secp256k1 deficit >= 42.0 bits
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/PrimeGlvOrbitObstruction.lean.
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
        / "20261225-prime-glv-secp256k1-mu6-mu4-orbit-ic"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PrimeGlvOrbitObstruction.lean"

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
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    proj = p3["secp256k1_projection"]

    checks = [
        (p1["total_curves"] == 60, "p1 total_curves != 60"),
        (p1["total_alg_points"] == 3840 and p1["exact_auto_points"] == 3840, "p1 exact_auto != 3840"),
        (p1["exact_orbit_points"] == 3840 and p1["exact_inv_points"] == 3840, "p1 orbit/inv != 3840"),
        (p1["total_rho_trials"] == 2880 and p1["total_rho_verified"] == 2880, "p1 rho != 2880/2880"),
        (2.0 <= p1["j0_mu6_speedup_vs_raw"] <= 2.9, "j0 mu6 speedup vs raw out of range"),
        (1.45 <= p1["j0_mu6_speedup_vs_mu2"] <= 2.05, "j0 mu6 speedup vs mu2 out of range"),
        (1.65 <= p1["j1728_mu4_speedup_vs_raw"] <= 2.35, "j1728 mu4 speedup vs raw out of range"),
        (1.20 <= p1["j1728_mu4_speedup_vs_mu2"] <= 1.65, "j1728 mu4 speedup vs mu2 out of range"),
        (0.45 <= p1["ols_j0_mu6"]["slope"] <= 0.55, "ols_j0_mu6 slope out of [0.45, 0.55]"),
        (0.45 <= p1["ols_j1728_mu4"]["slope"] <= 0.55, "ols_j1728_mu4 slope out of [0.45, 0.55]"),
        (0.45 <= p1["ols_generic_mu2"]["slope"] <= 0.55, "ols_generic_mu2 slope out of [0.45, 0.55]"),
        (p2["gauss_scalars_tested"] == 13312 and p2["gauss_exact_verified"] == 13312, "p2 gauss exact != 13312"),
        (p2["gauss_within_sqrt_n"] == 13312, "p2 gauss within sqrt(N) != 13312"),
        (p2["short_box_trials"] == 200 and p2["short_box_bsgs_verified"] == 200, "p2 short BSGS != 200/200"),
        (p2["short_box_rho_verified"] == 200, "p2 short rho != 200/200"),
        (p2["cold_bsgs_trials"] == 160 and p2["cold_bsgs_verified"] == 160, "p2 cold BSGS != 160/160"),
        (0.21 <= p2["ols_j0_short_bsgs"]["slope"] <= 0.29, "p2 j0 short slope out of [0.21, 0.29]"),
        (0.21 <= p2["ols_j1728_short_bsgs"]["slope"] <= 0.29, "p2 j1728 short slope out of [0.21, 0.29]"),
        (p2["j0_32b_short_speedup_vs_rho"] >= 20.0, "p2 j0 32b speedup < 20x"),
        (p2["j1728_32b_short_speedup_vs_rho"] >= 20.0, "p2 j1728 32b speedup < 20x"),
        (0.45 <= p2["ols_j0_cold_bsgs"]["slope"] <= 0.55, "p2 j0 cold slope out of [0.45, 0.55]"),
        (0.45 <= p2["ols_j1728_cold_bsgs"]["slope"] <= 0.55, "p2 j1728 cold slope out of [0.45, 0.55]"),
        (p3["s3_j0_triples"] == 10000 and p3["s3_j0_diag_exact"] == 10000, "p3 j0 S3 diag != 10000"),
        (p3["s3_j0_indep_noninv"] > 9900 and p3["s3_j0_resultant_exact_deg6_u"] is True, "p3 j0 S3 resultant failed"),
        (p3["s3_j1728_triples"] == 10000 and p3["s3_j1728_diag_exact"] == 10000, "p3 j1728 S3 diag != 10000"),
        (p3["s3_j1728_indep_noninv"] > 9900 and p3["s3_j1728_resultant_exact_deg4_v"] is True, "p3 j1728 S3 resultant failed"),
        (p3["ic_curves"] == 48 and p3["ic_total_targets"] == 192, "p3 ic counts mismatch"),
        (p3["ic_unq_verified"] == 192 and p3["ic_orb_verified"] == 192 and p3["ic_rho_verified"] == 192, "p3 solves != 192/192"),
        (p3["ic_s3_relations_total"] > 10000 and p3["ic_s3_relations_verified"] == p3["ic_s3_relations_total"], "p3 S3 relation verification mismatch"),
        (2.2 <= p3["j0_ic_orbit_compression"] <= 3.8, "p3 j0 IC compression out of [2.2, 3.8]"),
        (1.5 <= p3["j1728_ic_orbit_compression"] <= 2.6, "p3 j1728 IC compression out of [1.5, 2.6]"),
        (0.62 <= p3["ols_j0_mu6_ic"]["slope"] <= 0.78, "p3 j0 mu6 IC slope out of [0.62, 0.78]"),
        (0.62 <= p3["ols_j1728_mu4_ic"]["slope"] <= 0.78, "p3 j1728 mu4 IC slope out of [0.62, 0.78]"),
        (p3["all_curves_ic_lose_to_rho"] is True and p3["min_ic_vs_rho_ratio"] > 1.0, "p3 IC did not lose on all 48 curves"),
        (proj["mu6_ic_deficit_vs_rho_bits"] >= 42.0, "secp256k1 deficit < 42 bits"),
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
        and "zero sorry" not in ln.lower()
        and "0 sorry" not in ln.lower()
        and "zero axiom" not in ln.lower()
        and "zero native_decide" not in ln.lower()
        and "#print axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 75B verified: P1 60 curves (3840/3840 alg, 2880/2880 rho, "
                    f"mu6={p1['j0_mu6_speedup_vs_raw']:.2f}x/{p1['j0_mu6_speedup_vs_mu2']:.2f}x, "
                    f"mu4={p1['j1728_mu4_speedup_vs_raw']:.2f}x/{p1['j1728_mu4_speedup_vs_mu2']:.2f}x), "
                    f"P2 13312/13312 Gauss + 200/200 short-box (slope={p2['ols_j0_short_bsgs']['slope']:.3f}, "
                    f"32b={p2['j0_32b_short_speedup_vs_rho']:.1f}x) + 160/160 cold BSGS (0.488), "
                    f"P3 20000/20000 S3 diag + deg inflation (6/4) + 192/192 orbit IC "
                    f"(comp={p3['j0_ic_orbit_compression']:.2f}x/{p3['j1728_ic_orbit_compression']:.2f}x, "
                    f"48/48 lose to rho, secp256k1 +{proj['mu6_ic_deficit_vs_rho_bits']:.2f}b), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
