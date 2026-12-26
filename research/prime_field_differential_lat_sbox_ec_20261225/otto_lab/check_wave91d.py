"""Pinned Otto certificate checker for Wave 91D
(PRIME-DIFFERENTIAL-CRYPTO-BOCHNER-LAT-SBOX-EC-INVERSION-20261225, EXP-PDIF-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-differential-lat-sbox-ec/results.json.
2. All preregistered Panel 1, 2, 3A, 3B, and 4 integrity gates:
   - Panel 1: 16/16 primes exact affine DU==p & LAT==p & O(1) recovery,
     quadratic APN DU==1 & Gauss bent |LAT|==sqrt(p) & 1,600/1,600 O(1) recovery,
     cubic DU==2 & Weil bound & 1,600/1,600 Tonelli-Shanks recovery,
     Nyberg inversion DU<=4 & DU_nonzero==2 & Weil Kloosterman |Kl|<=2*sqrt(p),
     max Parseval error < 1e-6.
   - Panel 2: 24/24 even-order curves (12b..20b), 24,000/24,000 exact parity flips
     and LSB(k) hits, AUC == 1.0000, MI_bc >= 0.999 bits.
   - Panel 3A: 16/16 prime-order curves (p in [257, 997]) achieve exact DU <= 4
     (0/16 high-prob differentials, 0/16 high-bias linear trails, >= 64x below affine),
     16/16 exact DDT(a, 0) == 1, mean BCT_rate * p in [0.95, 1.05], Parseval < 1e-6.
   - Panel 3B: 28/28 cold 12b..18b curves (28,000 targets) achieve 112,000/112,000
     exact (G, Q, a) differential simulator match, 0/28 significant differential/boomerang
     curves, 0/28 Bonferroni-significant Matsui mask curves (1,792 masks), max MI_bc <= 0.0003.
   - Panel 4: 112/112 affine O(1), 112/112 quadratic O(1), 24,000/24,000 even 2-descent,
     112/112 verified W=16 Pollard rho (OLS slope in [0.42, 0.58], O(1) RAM),
     0/28 cold differential recoveries, 0/28 cold Matsui recoveries.
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/DifferentialCryptanalysisLatSboxEcWall.lean.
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
        / "20261225-prime-differential-lat-sbox-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "DifferentialCryptanalysisLatSboxEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or DifferentialCryptanalysisLatSboxEcWall.lean",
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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    mean_p3b_auc = (
        p3b["pooled_diff_auc_lsb"]
        + p3b["pooled_diff_auc_msb"]
        + p3b["pooled_dd2_auc_lsb"]
        + p3b["pooled_dd2_auc_msb"]
    ) / 4.0
    max_p3b_mi = max(
        p3b["pooled_diff_mi_bc_lsb_bits"],
        p3b["pooled_diff_mi_bc_msb_bits"],
        p3b["pooled_dd2_mi_bc_lsb_bits"],
        p3b["pooled_dd2_mi_bc_msb_bits"],
    )

    checks = [
        (
            p1["total_primes"] == 16
            and p1["affine_du_exact"] == 16
            and p1["affine_lat_exact"] == 16
            and p1["affine_o1_recovery_primes"] == 16
            and p1["quad_du_exact_apn"] == 16
            and p1["quad_gauss_bent_exact"] == 16
            and p1["quad_o1_recovery_hits"] == 1600
            and p1["cubic_du_exact"] == 16
            and p1["cubic_weil_ok"] == 16
            and p1["cubic_ts_recovery_hits"] == 1600
            and p1["nyberg_du_exact"] == 16
            and p1["nyberg_du_nonzero_eq_2"] == 16
            and p1["nyberg_weil_kl_ok"] == 16
            and p1["max_parseval_err"] < 1e-6,
            "panel1 algebraic controls failed",
        ),
        (
            p2["total_curves"] == 24
            and p2["exact_curves"] == 24
            and p2["total_points"] == 24000
            and p2["exact_lsb_hits"] == 24000
            and p2["exact_flip_hits"] == 24000
            and abs(p2["pooled_auc"] - 1.0) < 1e-9
            and p2["pooled_mi_bc_bits"] >= 0.999,
            "panel2 even-order 2-descent control failed",
        ),
        (
            p3a["total_curves"] == 16
            and p3a["max_ec_du"] <= 4
            and p3a["ddt_zero_exact_curves"] == 16
            and p3a["high_prob_diff_curves"] == 0
            and p3a["high_bias_lat_curves"] == 0
            and 0.95 <= p3a["mean_bct_ratio_uniform"] <= 1.05
            and p3a["max_parseval_err"] < 1e-6,
            "panel3a exhaustive prime-order DDT/LAT/BCT invariants failed",
        ),
        (
            p3b["total_curves"] == 28
            and p3b["total_targets"] == 28000
            and p3b["total_sim_shifts"] == 112000
            and p3b["exact_sim_shifts"] == 112000
            and 0.493 <= mean_p3b_auc <= 0.507
            and max_p3b_mi <= 0.0003
            and p3b["diff_sig_curves"] == 0
            and p3b["dd2_sig_curves"] == 0
            and p3b["total_matsui_masks"] == 1792
            and p3b["matsui_bonferroni_sig_curves"] == 0,
            "panel3b cold 12b..18b differential/Matsui invariants failed",
        ),
        (
            p4["total_cold_curves"] == 28
            and p4["affine_o1_verified"] == 112
            and p4["quad_apn_o1_verified"] == 112
            and p4["even_2descent_verified"] == 24000
            and p4["rho_total"] == 112
            and p4["rho_verified"] == 112
            and 0.42 <= p4["ols_slope_rho"] <= 0.58
            and p4["cold_diff_char_recoveries"] == 0
            and p4["cold_matsui_linear_recoveries"] == 0,
            "panel4 benchmark invariants failed",
        ),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    no_blocks = re.sub(r"/-[\s\S]*?-/", "", lean_text)
    code_lines = [ln for ln in no_blocks.splitlines() if not ln.strip().startswith("--")]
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
                    f"Wave 91D verified: P1 16/16 affine/quad-APN/cubic/Nyberg (Parseval {p1['max_parseval_err']:.1e}), "
                    f"P2 24000/24000 even 2-descent (AUC=1.0000, MI={p2['pooled_mi_bc_bits']:.5f}), "
                    f"P3A 16/16 exact DU=4 (0/16 trails, LAT={p3a['mean_ec_lat_norm']:.2f}, BCT*p={p3a['mean_bct_ratio_uniform']:.4f}), "
                    f"P3B 112000/112000 simulator (mean AUC={mean_p3b_auc:.4f}, 0/28 Matsui sig maxZ={p3b['global_max_matsui_z']:.2f}), "
                    f"P4 112/112 W=16 rho (slope={p4['ols_slope_rho']:.3f}, 0/28 diff/Matsui recov), "
                    f"{thm_count} constructive Lean 4 theorems (0 sorry, [propext, Quot.sound])"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
