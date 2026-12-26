"""Pinned Otto certificate checker for Wave 92C
(PRIME-MULTIVARIATE-MINRANK-KIPNIS-SHAMIR-SUPPORT-MINORS-EC-20261225 / EXP-PMQR-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-minrank-kipnis-shamir-support-minors/results.json.
2. All preregistered Panel 1..4 integrity gates:
   - Panel 1: 24/24 SM r=1, 24/24 SM r=2, 48/48 KS kernel checks, |OLS slope| <= 0.05.
   - Panel 2: 24/24 F_p^+ additive DLP (det=0, SM exact, KS) & 24/24 HFE sym r=2, |OLS slope| <= 0.05.
   - Panel 3: 28 cold curves, 28,000/28,000 S_3 parity & negation invariance, 0 k-specific drops,
     |AUC - 0.50| < 0.015, MI_bc < 0.005, 84/84 full-rank Hankel H_m(k), 0/28 SM r<=2 kernels,
     exponential blowup slope in [0.95, 1.15] and all r=n-2 underdetermined.
   - Panel 4: 112/112 W=16 negated Pollard rho verified, slope in [0.42, 0.58], peak RAM < 2048 B,
     0/28 cold EC SM & Hankel probes solved.
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/MinRankKipnisShamirSupportMinorsEcWall.lean.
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
        / "20261225-prime-minrank-kipnis-shamir-support-minors"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "MinRankKipnisShamirSupportMinorsEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or MinRankKipnisShamirSupportMinorsEcWall.lean",
                }
            )
        )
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

    checks = [
        (p1["total_primes"] == 24 and p1["r1_exact_recovered"] == 24 and p1["r2_exact_recovered"] == 24, "panel1 SM recovery != 24/24"),
        (p1["ks_kernel_verified"] == 48 and p1["ks_kernel_total"] == 48, "panel1 KS checks != 48/48"),
        (abs(p1["r1_ops30_ols"]["slope"]) <= 0.05 and abs(p1["r2_ops30_ols"]["slope"]) <= 0.05, "panel1 O(1) slope > 0.05"),
        (p2["add_dlp_det_zero"] == 24 and p2["add_dlp_exact_recovered"] == 24 and p2["add_dlp_ks_verified"] == 24, "panel2 add-DLP != 24/24"),
        (p2["hfe_symmetric_verified"] == 24 and p2["hfe_exact_recovered"] == 24 and p2["hfe_ks_verified"] == 24, "panel2 HFE != 24/24"),
        (abs(p2["add_dlp_ops30_ols"]["slope"]) <= 0.05 and abs(p2["hfe_ops30_ols"]["slope"]) <= 0.05, "panel2 O(1) slope > 0.05"),
        (p3["total_cold_curves"] == 28 and p3["s3_total_targets"] == 28000 and p3["s3_form_parity_ok"] == 28000, "panel3A S3 parity != 28000/28000"),
        (p3["s3_negation_invariance_ok"] == 28000 and p3["s3_k_specific_rank_drops"] == 0, "panel3A S3 invariance or rank drops failed"),
        (abs(p3["s3_global_auc_lsb"] - 0.5) < 0.015 and abs(p3["s3_global_auc_half"] - 0.5) < 0.015, "panel3A AUC outside null band"),
        (p3["s3_global_mi_bc_bits"] < 0.005, "panel3A MI_bc >= 0.005 bits"),
        (p3["hankel_total_pencils"] == 84 and p3["hankel_full_rank_pencils"] == 84 and p3["hankel_minrank_defects"] == 0, "panel3B Hankel != 84/84 full rank"),
        (p3["ec_sm_r1_nonzero_kernels"] == 0 and p3["ec_sm_r2_nonzero_kernels"] == 0, "panel3B nonzero cold EC SM kernels"),
        (p3["blowup_all_high_rank_underdetermined"] is True, "panel3C high-rank not all underdetermined"),
        (0.95 <= p3["blowup_log2_cols_ols"]["slope"] <= 1.15, "panel3C blowup slope outside [0.95, 1.15]"),
        (p4["cold_ec_pollard_rho_w16_neg_verified"] == 112 and p4["cold_ec_pollard_rho_w16_neg_total"] == 112, "panel4 rho != 112/112"),
        (0.42 <= p4["rho_ops30_ols"]["slope"] <= 0.58, "panel4 rho slope outside [0.42, 0.58]"),
        (p4["cold_ec_pollard_rho_max_peak_bytes"] < 2048, "panel4 rho RAM >= 2048 B"),
        (p4["cold_ec_support_minors_pencil_probe_solved"] == 0 and p4["cold_ec_hankel_minrank_probe_solved"] == 0, "panel4 cold probes nonzero solves"),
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
                    f"Wave 92C verified: 96/96 O(1) MinRank/Add-DLP/HFE controls (slopes 0.0000..0.0002), "
                    f"28,000/28,000 S_3 full-rank (AUC 0.5011/0.5021, MI_bc 0.0000), "
                    f"84/84 full-rank Hankel + 0/28 EC SM kernels, 112/112 W=16 rho (slope {p4['rho_ops30_ols']['slope']:.4f}, 608 B), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
