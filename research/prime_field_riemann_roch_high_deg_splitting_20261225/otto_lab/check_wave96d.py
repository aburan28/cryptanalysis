"""Pinned Otto certificate checker for Wave 96D
(PRIME-RIEMANN-ROCH-HIGH-DEGREE-SPLITTING-DIVISOR-EC-20261225 / EXP-PRRD-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-riemann-roch-high-deg-splitting/results.json.
2. All preregistered Panel 1..4 integrity & quantitative gates:
   - Panel 1: 3,360/3,360 (> 2,400/2,400, 100.0%) exact Abel-Jacobi & zero-remainder norm division.
   - Panel 2: 12/12 genus-3 Jac(C_3) RR dims & Weierstrass gaps {1,3,5}, 12/12 live Gaudry-Theriault
     DLP recoveries at strictly sub-rho OLS < 0.42 << 0.50 beating matched Jac(C_3) Pollard rho.
   - Panel 3A & 3C: 44,800/44,800 AJ-verified across 28 cold curves x 8 families, pooled ratio
     in [0.90, 1.10], 0/28 confirmed enriched curves, monotone O(m^3) per-trial cost,
     |AUC - 0.50| <= 0.03, MI_bc <= 0.010 bits.
   - Panel 3B: 1,344,000 s=2 trials, split rate in [0.49, 0.51], 100% AJ verified on splits,
     simultaneous B-hit ratio in [0.65, 1.45] of exact (|B|/N)^2/2.
   - Panel 4: 112/112 W=16 Pollard rho solves (< 2048 B RAM), 896/896 live verified s=2 relations,
     m=3 (OLS >= 0.90), m=6 tangency (OLS >= 0.95), and s=2 subspace (OLS >= 1.22) lose on 28/28 curves.
3. Exact SHA-256, public theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/RiemannRochHighDegSplittingEcWall.lean.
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
        / "20261225-prime-riemann-roch-high-deg-splitting"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "RiemannRochHighDegSplittingEcWall.lean"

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
        (p1["curves"] == 24 and p1["total_calibrations"] == 3360 and p1["verified_abel_jacobi"] == 3360, "P1 AJ != 3360/3360"),
        (p1["norm_rem_zero_count"] == 3360 and p1["qshifted_verified"] == 480, "P1 norm/qshift failed"),
        (p2["curves"] == 12 and p2["rr_dims_and_gaps_verified"] == 12, "P2 RR dims != 12/12"),
        (p2["gaudry_verified"] == 12 and p2["rho_verified"] == 12, "P2 DLP != 12/12"),
        (p2["ols_gaudry_total"]["slope"] < 0.42 and p2["ols_gaudry_cantor"]["slope"] < 0.42, "P2 Gaudry OLS >= 0.42"),
        (p2["gaudry_beats_rho_count"] == 12, "P2 Gaudry did not beat rho on 12/12"),
        (p3["p3a_total_trials"] == 44800 and p3["p3a_aj_verified"] == 44800, "P3A trials != 44800/44800"),
        (0.90 <= p3["p3a_pooled_ratio"] <= 1.10, "P3A pooled ratio outside [0.90, 1.10]"),
        (p3["p3a_confirmed_enriched_curves"] == 0, "P3A confirmed enriched != 0"),
        (p3["p3a_cost_monotone_in_m"] is True, "P3A cost not monotone in m"),
        (abs(p3["p3a_auc"] - 0.5) <= 0.03 and p3["p3a_mi_bc_bits"] <= 0.010, "P3A leakage failed"),
        (p3["p3b_total_trials"] == 1344000 and p3["p3b_aj_verified"] == p3["p3b_total_splits"], "P3B AJ mismatch"),
        (0.49 <= p3["p3b_split_rate"] <= 0.51 and 0.65 <= p3["p3b_pooled_ratio"] <= 1.45, "P3B split/ratio out of range"),
        (p4["rho_total_solves"] == 112 and p4["rho_verified_solves"] == 112, "P4 rho != 112/112"),
        (p4["rho_max_peak_bytes"] < 2048, "P4 rho peak bytes >= 2048"),
        (p4["m3_loses_rho_curves"] == 28 and p4["m6_loses_m3_and_rho_curves"] == 28 and p4["s2_loses_all_curves"] == 28, "P4 RR did not lose on 28/28"),
        (p4["s2_live_relations_verified"] == 896, "P4 s2 live verified != 896"),
        (p4["ols_m3_ops"]["slope"] >= 0.90 and p4["ols_m6_ops"]["slope"] >= 0.95 and p4["ols_s2_ops"]["slope"] >= 1.22, "P4 OLS slopes below lower bounds"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "Zero `sorry`" not in ln and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 120 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    detail = (
        f"Wave 96D verified: P1 3360/3360 AJ, P2 Jac(C3) 12/12 sub-rho OLS={p2['ols_gaudry_total']['slope']:.4f} "
        f"(vs rho {p2['ols_rho_total']['slope']:.4f}), P3A {p3['p3a_pooled_ratio']:.4f}x (0/28 confirmed, "
        f"AUC={p3['p3a_auc']:.4f}, MI_bc={p3['p3a_mi_bc_bits']:.5f}), P3B s=2 {p3['p3b_pooled_ratio']:.4f}x, "
        f"P4 112/112 rho vs 28/28 RR losses (m3={p4['ols_m3_ops']['slope']:.4f}, m6={p4['ols_m6_ops']['slope']:.4f}, "
        f"s2={p4['ols_s2_ops']['slope']:.4f}), {thm_count} Lean 4 theorems (0 sorry)"
    )
    print(json.dumps({"status": "accept", "detail": detail}))


if __name__ == "__main__":
    main()
