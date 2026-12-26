"""Pinned Otto certificate checker for Wave 103D
(PRIME-ELLIPTIC-CURVE-SPECTRAL-GRAPH-RAMANUJAN-LPS-EXPANDER-EC-20261225 / EXP-PRAM-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-spectral-graph-ramanujan-ec/results.json.
2. All preregistered Panels 1..4 integrity gates:
   - Panel 1: 16/16 abelian Cayley spectra fixed-k O(1/N) gap decay (OLS in [-1.25, -0.75]),
     Alon-Roichman bounded expansion (mean |lambda_2|/d <= 0.65), and 24/24 planted
     2-community SBM/barbell Fiedler exact recovery (accuracy = 1.0, ARI = 1.0, iter OLS <= 0.25).
   - Panel 2: 12/12 exact F_{p^2} Phi_2 supersingular 2-isogeny Ramanujan graphs X(p, 2)
     satisfying Pizer's Ramanujan bound |lambda_2| <= 2*sqrt(2).
   - Panel 3A: 16/16 small prime-order E(F_p) exact Cayley isomorphism, 100% degree 4,
     max return-prob diff < 1e-14 (t=1..8), 100% identical r-ball counts (r=1..4), and
     global Fiedler/PageRank/resistance OLS >= 1.00.
   - Panel 3B: 28 cold curves (28,000 targets), 0/28 significant, mean AUC in [0.48, 0.52],
     mean MI_bc <= 0.02 bits, max |Z| < 3.5, 0/28 cold solves.
   - Panel 4: 112/112 verified W=16 negation Pollard rho solves (OLS in [0.44, 0.56],
     RAM < 2048 B), beating global spectral/PageRank (OLS >= 1.00) on 28/28 cold curves.
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/SpectralGraphRamanujanVertexTransitiveEcWall.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-spectral-graph-ramanujan-ec" / "results.json"
    lean_path = study_dir / "lean" / "SpectralGraphRamanujanVertexTransitiveEcWall.lean"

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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    lean_code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.lstrip().startswith("--") and not ln.lstrip().startswith("/-") and not ln.lstrip().startswith("Zero Mathlib")
    ]
    lean_code = "\n".join(lean_code_lines)
    has_sorry = bool(re.search(r"\bsorry\b", lean_code))
    has_native = bool(re.search(r"\bnative_decide\b", lean_code))
    has_axiom = bool(re.search(r"(?m)^\s*axiom\s+", lean_code))

    checks = [
        ("p1_primes", p1["abelian_primes_count"] == 16),
        ("p1_fixed_ols", -1.25 <= p1["fixed_gap_ols_slope"] <= -0.75),
        ("p1_ar_mu", p1["ar_mean_mu_norm"] <= 0.65),
        ("p1_comm_exact", p1["community_exact_recoveries"] == 24),
        ("p1_comm_ari", abs(p1["community_mean_ari"] - 1.0) < 1e-12),
        ("p1_comm_iter_ols", p1["community_iter_ols_slope"] <= 0.25),
        ("p2_ramanujan", p2["ramanujan_satisfied"] == 12),
        ("p2_bound", p2["max_lambda2_abs"] <= p2["ramanujan_bound"] + 1e-9),
        ("p3a_iso", p3a["exact_isomorphism_count"] == 16),
        ("p3a_deg4", p3a["all_degree_4_count"] == 16),
        ("p3a_rballs", p3a["all_rballs_identical_count"] == 16),
        ("p3a_ret_diff", p3a["max_return_prob_diff"] < 1e-14),
        ("p3a_fiedler_ols", p3a["fiedler_global_ols_slope"] >= 1.0),
        ("p3a_pr_ols", p3a["pagerank_global_ols_slope"] >= 1.0),
        ("p3a_reff_ols", p3a["reff_global_ols_slope"] >= 1.0),
        ("p3b_targets", p3b["total_cold_targets"] == 28000),
        ("p3b_sig", p3b["significant_curves"] == 0),
        ("p3b_solves", p3b["cold_solves"] == 0),
        ("p3b_auc", 0.48 <= p3b["mean_auc"] <= 0.52),
        ("p3b_mi", p3b["mean_mi_bc"] <= 0.02),
        ("p3b_max_z", p3b["max_abs_z"] < 3.5),
        ("p4_rho_verified", p4["rho_verified"] == 112),
        ("p4_rho_ols", 0.44 <= p4["rho_ols_slope"] <= 0.56),
        ("p4_rho_ram", p4["rho_ram_bytes"] < 2048),
        ("p4_spec_ols", p4["spectral_ec_ols_slope"] >= 1.0),
        ("p4_rho_wins", p4["rho_beats_spectral_count"] == 28),
        ("p4_local_solves", p4["local_probe_cold_solves"] == 0),
        ("p5_lean_theorems", thm_count >= 150 and art.get("lean_theorem_count") == thm_count),
        ("p5_lean_clean", not has_sorry and not has_native and not has_axiom),
    ]

    failed = [name for name, ok in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "detail": f"failed checks: {failed}"}))
        return

    detail = (
        f"Wave 103D verified: P1 fixed-k OLS {p1['fixed_gap_ols_slope']:.4f} / AR mu {p1['ar_mean_mu_norm']:.4f} / "
        f"SBM+Barbell {p1['community_exact_recoveries']}/24, P2 X(p,2) Ramanujan {p2['ramanujan_satisfied']}/12 "
        f"(max |l2| {p2['max_lambda2_abs']:.4f}), P3A {p3a['exact_isomorphism_count']}/16 iso + "
        f"ret_diff {p3a['max_return_prob_diff']:.1e} + Fiedler OLS {p3a['fiedler_global_ols_slope']:.4f}, "
        f"P3B 0/28 sig (AUC {p3b['mean_auc']:.4f}, MI {p3b['mean_mi_bc']:.4f}, max|Z| {p3b['max_abs_z']:.2f}), "
        f"P4 112/112 W=16 rho (OLS {p4['rho_ols_slope']:.4f}, beats spectral 28/28, 18b {p4['b18_spectral_to_rho_ec_ratio']:.1f}x EC), "
        f"P5 {thm_count} Core Lean 4 theorems (0 sorry)"
    )
    print(json.dumps({"status": "accept", "detail": detail}))


if __name__ == "__main__":
    main()
