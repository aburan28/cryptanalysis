"""Pinned Otto certificate checker for Wave 105D
(PRIME-CONVEX-LP-SDP-GRADIENT-DESCENT-RELAXATION-EC-WALL-20261225, EXP-PCON-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-convex-lp-sdp-gradient-relaxation-ec/results.json
   and lean/ConvexLpSdpGradientRelaxationEcWall.lean.
2. All preregistered Panels 1A, 1B, 2, 3A, 3B, 4, and 5 integrity gates:
   - Panel 1A: 24/24 convex bisection exact solves, OLS < 0.14, 1 unique local min, min rho_1 > 0.99
   - Panel 1B: 24/24 L1-ISTA sparse binary exact recoveries on [0, 1]^32 (wt=4, m=20)
   - Panel 2:  24/24 unwrapped binary coordinate-descent solves, 0 traps, max_flips_over_b <= 1.0, OLS < 0.14
   - Panel 3A: 16 curves (p in [101, 509]), mean_frac_1d in [0.30, 0.36], OLS_1d in [0.92, 1.08],
               R^2 > 0.99, mean_ham_scaled_beff in [0.85, 1.15], mean_abs_rho_1 < 0.12,
               mean_abs_rho_ham1 < 0.08, convex control max local min == 1 and min rho_1 > 0.99
   - Panel 3B/4: 28 curves (12..18b), 112/112 W=16 negation Pollard rho verified solves,
                 rho OLS in [0.42, 0.58], 0/28 cold curve solves for all 6 local/convex optimizers,
                 28,000 gradient probes with AUC in [0.48, 0.52], MI_bc < 0.01, max |Z| < 3.5
   - Panel 5: >= 150 public Lean 4 theorems, 0 sorry/axiom/native_decide.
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
        / "20261225-prime-convex-lp-sdp-gradient-relaxation-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "ConvexLpSdpGradientRelaxationEcWall.lean"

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
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_4_summary"]

    checks = [
        (p1a["total"] == 24 and p1a["solved"] == 24, "P1A bisection != 24/24"),
        (0.04 <= p1a["ols_slope"] <= 0.14, "P1A ols_slope out of [0.04, 0.14]"),
        (p1a["max_local_min_count"] == 1, "P1A max_local_min_count != 1"),
        (p1a["min_lag1_autocorr"] > 0.99, "P1A min_lag1_autocorr <= 0.99"),
        (p1b["total"] == 24 and p1b["solved"] == 24, "P1B L1-ISTA != 24/24"),
        (p2["total"] == 24 and p2["solved"] == 24, "P2 binary CD != 24/24"),
        (p2["total_spurious_traps"] == 0, "P2 spurious traps != 0"),
        (p2["max_flips_over_b"] <= 1.0, "P2 flips > b"),
        (0.04 <= p2["ols_slope_probes"] <= 0.14, "P2 ols_slope_probes out of [0.04, 0.14]"),
        (p3a["total_curves"] == 16, "P3A total_curves != 16"),
        (0.30 <= p3a["mean_frac_1d"] <= 0.36, "P3A mean_frac_1d out of [0.30, 0.36]"),
        (0.92 <= p3a["ols_1d_slope"] <= 1.08, "P3A ols_1d_slope out of [0.92, 1.08]"),
        (p3a["ols_1d_r2"] > 0.99, "P3A ols_1d_r2 <= 0.99"),
        (0.85 <= p3a["mean_ham_scaled_beff"] <= 1.15, "P3A mean_ham_scaled_beff out of [0.85, 1.15]"),
        (p3a["mean_abs_rho_1"] < 0.12, "P3A mean_abs_rho_1 >= 0.12"),
        (p3a["mean_abs_rho_ham1"] < 0.08, "P3A mean_abs_rho_ham1 >= 0.08"),
        (p3a["convex_max_local_min_1d"] == 1, "P3A convex_max_local_min_1d != 1"),
        (p3a["convex_min_rho_1"] > 0.99, "P3A convex_min_rho_1 <= 0.99"),
        (p3b["total_curves"] == 28 and p3b["total_targets"] == 112, "P3B/4 count mismatch"),
        (p3b["total_probes"] == 28000, "P3B total_probes != 28000"),
        (p3b["rho_targets_solved"] == 112 and p3b["rho_curves_solved"] == 28, "Rho != 112/112"),
        (0.42 <= p3b["rho_ols_slope"] <= 0.58, "Rho OLS slope out of [0.42, 0.58]"),
        (p3b["hc1d_curves_solved"] == 0, "hc1d_curves_solved != 0"),
        (p3b["ham_curves_solved"] == 0, "ham_curves_solved != 0"),
        (p3b["sa_curves_solved"] == 0, "sa_curves_solved != 0"),
        (p3b["bisect_curves_solved"] == 0, "bisect_curves_solved != 0"),
        (p3b["ista_curves_solved"] == 0, "ista_curves_solved != 0"),
        (p3b["bin_cd_curves_solved"] == 0, "bin_cd_curves_solved != 0"),
        (0.48 <= p3b["mean_grad_1d_auc"] <= 0.52, "mean_grad_1d_auc out of [0.48, 0.52]"),
        (0.48 <= p3b["mean_grad_ham_auc"] <= 0.52, "mean_grad_ham_auc out of [0.48, 0.52]"),
        (p3b["mean_grad_1d_mi_bc"] < 0.01 and p3b["mean_grad_ham_mi_bc"] < 0.01, "MI_bc >= 0.01"),
        (p3b["max_abs_z_leakage"] < 3.5, "max_abs_z_leakage >= 3.5"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 105D verified: Controls 24/24 bisect + 24/24 L1-ISTA + 24/24 bin-CD (0 traps); "
                    f"P3A 16 curves 1D={p3a['mean_frac_1d']:.4f} (OLS {p3a['ols_1d_slope']:.3f}, R2={p3a['ols_1d_r2']:.4f}), "
                    f"Ham*beff={p3a['mean_ham_scaled_beff']:.4f}, |rho1|={p3a['mean_abs_rho_1']:.4f}; "
                    f"P3B/4 112/112 rho (OLS {p3b['rho_ols_slope']:.4f}) vs 0/28 all 6 cold optimizers, "
                    f"28k probes AUC1d={p3b['mean_grad_1d_auc']:.4f} max|Z|={p3b['max_abs_z_leakage']:.2f}; "
                    f"{thm_count} Core Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
