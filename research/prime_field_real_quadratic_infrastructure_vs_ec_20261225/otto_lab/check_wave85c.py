"""Pinned Otto certificate checker for Wave 85C (PRIME-REAL-QUADRATIC-INFRASTRUCTURE-PELL-VS-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261226-prime-real-quadratic-infrastructure-vs-ec/results.json.
2. All preregistered Panel 1..4 integrity gates:
   - Panel 1: 24/24 exact Pell fundamental units (max err < 1e-8), 2,400/2,400 giant-step
     distance additivity & norm multiplicativity, 100% monotonicity & norm compression.
   - Panel 2: 20/20 IC and 20/20 BSGS exact target recoveries, IC ideal_ops OLS slope < 0.38
     << BSGS slope, top-4 ops speedup > 1.0x.
   - Panel 3: 28 cold curves (28,000 pairs), triangular mean in [0.328, 0.339], |pooled Z| < 2.0,
     |r_1| < 0.02, AUC in [0.493, 0.507], MI_bc <= 0.0002b, 0/28,000 exact mult-norm hits.
   - Panel 4: 112/112 bitwise rho & 112/112 cfrac rho verified, O(1) RAM < 2048 B,
     cfrac div/inv overhead > 1.5x, 0/28 smooth-x IC cold recoveries.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/RealQuadraticInfrastructureVsEc.lean.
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
        / "20261226-prime-real-quadratic-infrastructure-vs-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "RealQuadraticInfrastructureVsEc.lean"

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
    p4 = d["panel4_summary"]

    checks = [
        (p1["total_discriminants"] == 24 and p1["pell_verified"] == 24, "panel1 pell != 24/24"),
        (p1["regulator_verified"] == 24 and p1["max_regulator_abs_err"] < 1e-8, "panel1 reg err"),
        (p1["total_pairs"] == 2400 and p1["pairs_additivity_ok"] == 2400, "panel1 pairs != 2400/2400"),
        (p1["pairs_drift_le_ln_d_ok"] == 2400 and p1["pairs_norm_mult_ok"] == 2400, "panel1 drift/norm"),
        (p1["all_steps_monotone"] and p1["all_reduced_norm_compressed"], "panel1 mono/compress"),
        (p2["total_discriminants"] == 20 and p2["ic_verified"] == 20 and p2["bsgs_verified"] == 20, "panel2 verify != 20/20"),
        (p2["ic_ops_ols"]["slope"] < 0.38, "panel2 ic_ops slope >= 0.38"),
        (p2["bsgs_ops_ols"]["slope"] >= 0.45, "panel2 bsgs_ops slope < 0.45"),
        (p2["top4_ops_speedup"] > 1.0, "panel2 top4 ops speedup <= 1.0"),
        (p3["total_curves"] == 28 and p3["total_consec_pairs"] == 28000, "panel3 counts"),
        (0.328 <= p3["pooled_step_mean"] <= 0.339 and abs(p3["pooled_step_z"]) < 2.0, "panel3 tri mean/Z"),
        (abs(p3["pooled_lag1_r1"]) < 0.02, "panel3 |r1| >= 0.02"),
        (0.493 <= p3["pooled_ordering_auc"] <= 0.507, "panel3 AUC out of band"),
        (p3["pooled_mi_bc_bits"] <= 0.0002, "panel3 MI_bc > 0.0002"),
        (p3["exact_int_mult_hits"] == 0 and p3["smooth_rel_hits"] == 0, "panel3 mult hits != 0"),
        (p4["total_rho_targets"] == 112 and p4["rho_w16_verified"] == 112, "panel4 rho != 112/112"),
        (p4["cfrac_rho_w16_verified"] == 112, "panel4 cfrac rho != 112/112"),
        (p4["max_rho_peak_bytes"] < 2048, "panel4 rho RAM >= 2048"),
        (p4["cfrac_over_rho_div_inv_overhead"] > 1.5, "panel4 cfrac div/inv overhead <= 1.5"),
        (p4["smooth_x_ic_recovered"] == 0, "panel4 smooth-x IC != 0/28"),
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
        and "#print axioms" not in ln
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
                    f"Wave 85C verified: 24/24 Pell + 2400/2400 pairs, 20/20 IC (slope {p2['ic_ops_ols']['slope']:.4f}) "
                    f"vs BSGS ({p2['bsgs_ops_ols']['slope']:.4f}, top4 {p2['top4_ops_speedup']:.2f}x ops), "
                    f"28 cold EC curves (r1={p3['pooled_lag1_r1']:.5f}, AUC={p3['pooled_ordering_auc']:.5f}, "
                    f"MI={p3['pooled_mi_bc_bits']:.6f}b, 0/28000 mult), 112/112 rho + 112/112 cfrac-rho "
                    f"({p4['cfrac_over_rho_div_inv_overhead']:.2f}x div/inv), 0/28 smooth-x IC, "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
