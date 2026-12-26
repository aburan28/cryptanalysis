"""Pinned Otto certificate checker for Wave 104A (EXP-PECM-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-lenstra-ecm-curve-randomization-ec/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 24/24 balanced 28..48b semiprimes exact factor recovery, ECM OLS ops slope
     in log2(p) < 0.50 vs trial division in [0.95, 1.05], and 48b ops speedup >= 100x.
   - Panel 2: 24/24 primes (12..20b) find B=29-smooth curves and 24/24 solve via PH
     with OLS ops30 slope < 0.15.
   - Panel 3A & 3B: 28 cold curves (28,000 targets), 0 non-trivial gcd splits across
     all scalar-mul and Stage-1 affine denominators, 28/28 same-prime smooth neighbors
     with gcd(N, #E_s)=1 (Hom={0}), 84,000/84,000 Stage-1 Q_B != O and inverse-verified,
     max |Z_auc| < 3.5, 0/28 leaking curves, 0/28 cold solves.
   - Panel 4: 112/112 W=16 negation Pollard rho cold solves, O(1) RAM < 2048 B, 0 cold ECM solves.
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/LenstraEcmCurveRandomizationEcWall.lean.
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
        / "20261225-prime-lenstra-ecm-curve-randomization-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "LenstraEcmCurveRandomizationEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {"status": "reject", "detail": "missing results.json or Lean file"}
            )
        )
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        print(
            json.dumps(
                {"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}
            )
        )
        return
    if art.get("lean_sha256") != lean_sha:
        print(
            json.dumps(
                {"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}
            )
        )
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["total_semiprimes"] == 24 and p1["verified_factors"] == 24, "panel1 != 24/24"),
        (p1["ecm_ops_ols_vs_log2_p"]["slope"] < 0.50, "panel1 ecm slope_p >= 0.50"),
        (0.95 <= p1["td_ops_ols_vs_log2_p"]["slope"] <= 1.05, "panel1 td slope_p out of range"),
        (p1["bits_48_mean_ops_speedup"] >= 100.0, "panel1 48b ops speedup < 100x"),
        (p2["total_primes"] == 24 and p2["smooth_curves_found"] == 24 and p2["ph_verified"] == 24, "panel2 != 24/24"),
        (p2["ph_ops30_ols_vs_log2_p"]["slope"] < 0.15, "panel2 ph slope >= 0.15"),
        (p3["total_cold_curves"] == 28 and p3["total_cold_targets"] == 28000, "panel3 targets != 28000"),
        (p3["p3a_nontrivial_gcd_splits"] == 0 and p3["p3a_coprime_denoms"] == p3["p3a_total_affine_denoms"], "panel3a gcd split detected"),
        (p3["p3b_stage1_nontrivial_gcd_splits"] == 0, "panel3b stage1 gcd split detected"),
        (p3["p3a_smooth_neighbors_found"] == 28 and p3["p3a_hom_trivial_curves"] == 28, "panel3a Hom={0} != 28/28"),
        (p3["p3b_coprime_curve_b_pairs"] == 84, "panel3b coprime pairs != 84"),
        (p3["p3b_total_stage1_evals"] == 84000 and p3["p3b_non_infinity_count"] == 84000 and p3["p3b_inverse_verified_count"] == 84000, "panel3b stage1 bijection != 84000"),
        (p3["p3b_max_abs_z_auc"] < 3.5 and p3["p3b_leaking_curves"] == 0 and p3["p3b_cold_solves"] == 0, "panel3b leakage or solve detected"),
        (p4["total_rho_solves"] == 112 and p4["verified_rho_solves"] == 112, "panel4 rho != 112/112"),
        (p4["max_peak_bytes"] < 2048 and p4["cold_ecm_solves"] == 0, "panel4 rho RAM or cold ECM check failed"),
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
        and not ln.strip().startswith("#print")
        and "zero `sorry`" not in ln
        and "zero custom axioms" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(
            json.dumps(
                {"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}
            )
        )
        return
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
        print(
            json.dumps(
                {"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}
            )
        )
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 104A verified: P1 24/24 semiprimes (ECM slope_p {p1['ecm_ops_ols_vs_log2_p']['slope']:.4f}, "
                    f"48b {p1['bits_48_mean_ops_speedup']:.1f}x TD), P2 24/24 B=29-smooth PH (slope {p2['ph_ops30_ols_vs_log2_p']['slope']:.4f}), "
                    f"P3 0/{p3['p3a_total_affine_denoms']+p3['p3b_stage1_denoms']} splits, 28/28 Hom=0, 84000/84000 Stage-1 bijection "
                    f"(max|Z|={p3['p3b_max_abs_z_auc']:.3f}), P4 112/112 W=16 rho ({p4['max_peak_bytes']} B), "
                    f"P5 {thm_count} Core Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
