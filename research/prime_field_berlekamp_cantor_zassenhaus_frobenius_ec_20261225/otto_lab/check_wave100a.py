"""Pinned Otto certificate checker for Wave 100A (EXP-PBCZ-001 /
PRIME-BERLEKAMP-CANTOR-ZASSENHAUS-FROBENIUS-POLYFACS-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-berlekamp-cantor-zassenhaus-frobenius-ec/results.json.
2. All five preregistered panel integrity gates:
   - Panel 1A: 48/48 exact squarefree factorizations & dim ker(Q-I) agreement, d=16 OLS slope < 0.25.
   - Panel 1B: 72/72 exact ell-torsion and Schoof trace t mod ell recoveries across 24 curves.
   - Panel 2: 96/96 exact deg(gcd(F_k, x^p - x)) == 1 and x(G) recoveries, flat slopes < 0.25.
   - Panel 3A: 144/144 exact deg(phi_k)=k^2 & deg(psi_k^2)=k^2-1 (0 drops), 16/16 curves 100% Frobenius fixed.
   - Panel 3B: 112,000/112,000 deg==1 & exact [ell^{-1}]Q, mean AUC in [0.495, 0.505], max MI_bc < 0.05, 0/28 cold solves.
   - Panel 4: 112/112 W=16 negation rho solves (< 2048 B RAM, slope in [0.40, 0.58]) beating 28/28 seq k-scan (slope >= 0.95).
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/BerlekampCantorZassenhausFrobeniusEcWall.lean.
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
        / "20261225-prime-berlekamp-cantor-zassenhaus-frobenius-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "BerlekampCantorZassenhausFrobeniusEcWall.lean"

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
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1a["total_polys"] == 48 and p1a["verified_prod"] == 48 and p1a["verified_berlekamp_cz_match"] == 48, "panel1a != 48/48"),
        (p1a["ols_d16_ops_logp"]["slope"] < 0.25, "panel1a d16 slope >= 0.25"),
        (p1b["total_curve_ell_pairs"] == 72 and p1b["torsion_exact_pairs"] == 72 and p1b["trace_exact_pairs"] == 72, "panel1b != 72/72"),
        (p2["total_instances"] == 96 and p2["deg1_exact"] == 96 and p2["recovered_exact"] == 96, "panel2 != 96/96"),
        (p2["ols_k3_ops_logp"]["slope"] < 0.25 and p2["ols_k5_ops_logp"]["slope"] < 0.25, "panel2 slopes >= 0.25"),
        (p3a["total_deg_pairs"] == 144 and p3a["deg_exact_pairs"] == 144 and p3a["deg_drops"] == 0, "panel3a deg != 144/144"),
        (p3a["curves_100pct_fixed"] == 16 and p3a["total_frobenius_fixed"] == p3a["total_affine_points"], "panel3a frob != 100%"),
        (p3b["total_probes"] == 112000 and p3b["deg1_exact"] == 112000 and p3b["inv_root_exact"] == 112000, "panel3b deg1 != 112000"),
        (0.495 <= p3b["mean_auc_psi_lsb"] <= 0.505 and p3b["max_mi_bc_bits"] < 0.05 and p3b["cold_solves"] == 0, "panel3b leakage/solve failed"),
        (p3b["leaking_curves"] < 2, "panel3b falsifier triggered (>= 2/28 curves)"),
        (p4["rho_total"] == 112 and p4["rho_verified"] == 112 and p4["rho_max_peak_bytes"] < 2048, "panel4 rho != 112/112"),
        (p4["seq_k_total"] == 28 and p4["seq_k_verified"] == 28 and p4["cold_probe_solves"] == 0, "panel4 seq/probe failed"),
        (0.40 <= p4["ols_rho_ops_logn"]["slope"] <= 0.58 and p4["ols_seq_k_ops_logn"]["slope"] >= 0.95, "panel4 OLS slope failed"),
        (p4["ratio_18b_seq_over_rho_ops"] > 10.0, "panel4 18b speedup <= 10x"),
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
        and "Zero `sorry`" not in ln
        and "Standard axioms" not in ln
        and "#print axioms" not in ln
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
                    f"Wave 100A verified: P1A 48/48 (d=16 slope {p1a['ols_d16_ops_logp']['slope']:.4f}), "
                    f"P1B 72/72 Schoof, P2 96/96 small-k, P3A 144/144 deg + {p3a['total_frobenius_fixed']}/{p3a['total_affine_points']} frob, "
                    f"P3B 112000/112000 deg1 (AUC {p3b['mean_auc_psi_lsb']:.4f}, 0/28 solves), "
                    f"P4 112/112 rho ({p4['ols_rho_ops_logn']['slope']:.3f}) vs 28/28 seq ({p4['ols_seq_k_ops_logn']['slope']:.3f}, {p4['ratio_18b_seq_over_rho_ops']:.1f}x @18b), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
