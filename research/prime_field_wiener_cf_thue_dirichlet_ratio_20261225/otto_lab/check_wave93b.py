"""Pinned Otto certificate checker for Wave 93B (PRIME-WIENER-CONTINUED-FRACTION-THUE-DIRICHLET-RATIO-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-wiener-cf-thue-dirichlet-ratio/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - P1: 24/24 Wiener RSA recoveries, 0/24 cliff recoveries, 10/10 live TD verifications,
     Wiener CF OLS slope < 0.10 << 0.50, TD OLS slope in [0.45, 0.55], 60b speedup > 100,000x.
   - P2: 96/96 small-rational EC BSGS & 96/96 matched W=16 negation Pollard rho verified,
     BSGS OLS slope < 0.30 << 0.50, 22b speedup > 15x.
   - P3: 28 cold curves, 28,000 cold keys, 0/28 primary CF recoveries,
     all 6 CF AUCs in [0.490, 0.510], all 4 MI_bc <= 0.0005 bits,
     28,000/28,000 Thue congruence/product/sqrt bounds verified,
     mean norm radius in [0.58, 0.75], median B50/sqrt(N) >= 0.50,
     B50 OLS slope in [0.47, 0.53], 18b N^{1/4}-box rate < 0.01.
   - P4: 112/112 cold W=16 negation Pollard rho verified (OLS slope in [0.45, 0.55]),
     0/28 cold CF probe recoveries, <= 1/28 cold N^{1/4} rational-BSGS recoveries.
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/WienerCfThueDirichletRatioEcWall.lean.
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
        / "20261225-prime-wiener-cf-thue-dirichlet-ratio"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "WienerCfThueDirichletRatioEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or WienerCfThueDirichletRatioEcWall.lean",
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

    aucs = [
        p3["auc_len_half"],
        p3["auc_len_parity"],
        p3["auc_maxa_half"],
        p3["auc_maxa_parity"],
        p3["auc_khinchin_half"],
        p3["auc_khinchin_parity"],
    ]
    mis = [
        p3["mi_bc_len_half_bits"],
        p3["mi_bc_maxa_half_bits"],
        p3["mi_bc_khinchin_half_bits"],
        p3["mi_bc_len_parity_bits"],
    ]

    checks = [
        (p1["total_moduli"] == 24 and p1["wiener_recovered_count"] == 24, "P1 Wiener != 24/24"),
        (p1["cliff_recovered_count"] == 0, "P1 cliff != 0/24"),
        (p1["live_td_verified_count"] == 10, "P1 live TD verified != 10/10"),
        (p1["wiener_cf_steps_ols"]["slope"] < 0.10, "P1 Wiener CF slope >= 0.10"),
        (0.45 <= p1["td_steps_ols"]["slope"] <= 0.55, "P1 TD slope outside [0.45, 0.55]"),
        (p1["mean_60b_speedup"] > 100000.0, "P1 60b speedup <= 100,000x"),
        (p2["total_curves"] == 24 and p2["total_targets"] == 96, "P2 counts != 24/96"),
        (p2["bsgs_verified"] == 96 and p2["rho_verified"] == 96, "P2 verified != 96/96"),
        (p2["bsgs_ops_ols"]["slope"] < 0.30, "P2 BSGS slope >= 0.30"),
        (p2["speedup_22b_mean"] > 15.0, "P2 22b speedup <= 15x"),
        (p3["total_curves"] == 28 and p3["total_cold_keys"] == 28000, "P3 counts != 28/28000"),
        (p3["cf_primary_curve_recoveries"] == 0, "P3A primary CF recoveries != 0/28"),
        (all(0.490 <= a <= 0.510 for a in aucs), "P3A AUC outside [0.490, 0.510]"),
        (all(m <= 0.0005 for m in mis), "P3A MI_bc > 0.0005 bits"),
        (
            p3["thue_congruence_verified"] == 28000
            and p3["thue_product_bound_verified"] == 28000
            and p3["thue_sqrt_bound_verified"] == 28000,
            "P3B Thue bounds != 28000/28000",
        ),
        (0.58 <= p3["mean_norm_radius"] <= 0.75, "P3B mean norm radius outside [0.58, 0.75]"),
        (0.50 <= p3["median_norm_radius"] <= 0.72, "P3B median norm radius outside [0.50, 0.72]"),
        (0.47 <= p3["b50_ols"]["slope"] <= 0.53, "P3C B50 slope outside [0.47, 0.53]"),
        (p3["tier_18b_n14_box_rate"] < 0.01, "P3B 18b N^{1/4} hit rate >= 1%"),
        (p4["total_cold_curves"] == 28 and p4["total_rho_solves"] == 112 and p4["rho_verified"] == 112, "P4 rho != 112/112"),
        (0.45 <= p4["rho_ops_ols"]["slope"] <= 0.55, "P4 rho slope outside [0.45, 0.55]"),
        (p4["cold_cf_probe_solved"] == 0, "P4 cold CF probe != 0/28"),
        (p4["cold_rational_bsgs_n14_solved"] <= 1, "P4 cold N^{1/4} rational BSGS > 1/28"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [ln for ln in lean_text.splitlines() if not ln.strip().startswith("--")]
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
                    f"Wave 93B verified: P1 Wiener 24/24 (cliff 0/24, slope {p1['wiener_cf_steps_ols']['slope']:.4f} vs TD {p1['td_steps_ols']['slope']:.4f}, 60b {p1['mean_60b_speedup']/1e6:.2f}Mx), "
                    f"P2 RatBSGS 96/96 (slope {p2['bsgs_ops_ols']['slope']:.4f} vs rho {p2['rho_ops_ols']['slope']:.4f}, 22b {p2['speedup_22b_mean']:.1f}x), "
                    f"P3 CF 0/28, AUC {p3['auc_len_half']:.4f}, MI_bc {p3['mi_bc_len_half_bits']:.6f}b, Thue 28000/28000, B50/sqrt(N) {p3['median_norm_radius']:.4f} (slope {p3['b50_ols']['slope']:.4f}), 18b N14 {p3['tier_18b_n14_box_rate']*100:.3f}%, "
                    f"P4 Rho 112/112 (slope {p4['rho_ops_ols']['slope']:.4f}), cold CF 0/28, cold RatBSGS {p4['cold_rational_bsgs_n14_solved']}/28, "
                    f"P5 {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
