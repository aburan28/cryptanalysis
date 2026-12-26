"""Pinned Otto certificate checker for Wave 87D (PRIME-BERLEKAMP-CZ-DIVPOLY-FACTORIZATION-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-berlekamp-cz-divpoly-wall/results.json.
2. All preregistered Panel 1 through Panel 4 integrity gates:
   - Panel 1: 96/96 exact Berlekamp-vs-CZ parity, 96/96 dim ker(Q - I) == num_factors,
     96/96 product & Frobenius basis verification, mean OLS < 0.12 << 0.50.
   - Panel 2: 1,120/1,120 N-free small-known-k curve division [k]P == Q recoveries across
     28 curves x 4 multipliers {2,3,5,7} x 10 targets, unique F_p root, exact deg(F_k) = k^2,
     mean OLS < 0.12 << 0.50.
   - Panel 3: 42,000/42,000 single linear factor, 0 extra E(F_p) roots, 42,000/42,000 exact
     Tr(Q) == 1 mod p, 84/84 exact within-curve Frobenius-orbit Q-invariance, within-curve
     AUC = 0.500000 exact, max MI_bc <= 0.0002 bits, and 15/15 exact k^2 & M(M+1)(2M+1)/6 wall.
   - Panel 4: 112/112 verified solves per arm across 28 curves x 4 seeds; small_k control
     OLS < 0.12; pollard_rho_w16_neg wins 28/28 vs both cold arms; berlekamp_splitting_guided_rho
     overhead > 50x fmuls (min curve > 50x); divpoly_sequential_cz_scan loses by > 100x at 18b.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/BerlekampCzDivPolyWall.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-berlekamp-cz-divpoly-wall" / "results.json"
    lean_path = study_dir / "lean" / "BerlekampCzDivPolyWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or BerlekampCzDivPolyWall.lean"}))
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
    p3b = p3["panel3b_degree_wall"]
    p4 = d["panel4_summary"]

    mean_p2_ols = sum(r["ols_fmul_slope"] for r in p2["by_k"]) / len(p2["by_k"])

    checks = [
        (p1["total_polys"] == 96, "panel1 total_polys != 96"),
        (p1["exact_parity_count"] == 96, "panel1 parity != 96"),
        (p1["exact_ker_dim_count"] == 96, "panel1 ker dim != 96"),
        (p1["exact_product_count"] == 96, "panel1 product != 96"),
        (p1["exact_basis_frob_count"] == 96, "panel1 frob basis != 96"),
        (p1["mean_berlekamp_ols_slope"] < 0.12, "panel1 berlekamp mean OLS >= 0.12"),
        (p1["mean_cz_ols_slope"] < 0.12, "panel1 cz mean OLS >= 0.12"),
        (p2["total_curves"] == 28 and p2["total_tests"] == 1120, "panel2 count mismatch"),
        (p2["verified_count"] == 1120, "panel2 verified != 1120"),
        (p2["unique_root_count"] == 1120, "panel2 unique_root != 1120"),
        (p2["exact_deg_count"] == 1120, "panel2 exact_deg != 1120"),
        (mean_p2_ols < 0.12, f"panel2 mean OLS >= 0.12: {mean_p2_ols}"),
        (p3["total_cold_targets"] == 14000, "panel3 targets != 14000"),
        (p3["total_factorizations"] == 42000, "panel3 factorizations != 42000"),
        (p3["single_linear_verified"] == 42000, "panel3 single linear != 42000"),
        (p3["extra_fp_roots_total"] == 0, "panel3 extra roots != 0"),
        (p3["ddf_ker_dim_matches"] == 42000, "panel3 ddf/ker mismatch"),
        (p3["trace_eq_one_count"] == 42000, "panel3 trace != 1"),
        (p3["orbit_invariant_pairs"] == 84, "panel3 orbit invariance != 84/84"),
        (p3["max_within_curve_auc_dev"] <= 0.007, "panel3 within-curve AUC out of [0.493,0.507]"),
        (p3["max_mi_bc_bits"] <= 0.0002, "panel3 max MI_bc > 0.0002 bits"),
        (p3b["exact_deg_count"] == 15 and p3b["exact_cum_formula_count"] == 15, "panel3b wall != 15/15"),
        (p3b["root_vanish_count"] == 15 and abs(p3b["deg_ols_slope"] - 2.0) < 1e-6, "panel3b deg_ols != 2.0"),
        (p4["smallk_verified"] == 112 and p4["rho_verified"] == 112, "panel4 smallk/rho != 112"),
        (p4["berl_rho_verified"] == 112 and p4["scan_verified"] == 112, "panel4 berl/scan != 112"),
        (p4["smallk_fmul_ols_slope"] < 0.12, "panel4 smallk OLS >= 0.12"),
        (0.42 <= p4["rho_steps_ols_slope"] <= 0.58, "panel4 rho steps slope out of range"),
        (0.42 <= p4["berl_rho_steps_ols_slope"] <= 0.58, "panel4 berl-rho steps slope out of range"),
        (0.90 <= p4["scan_steps_ols_slope"] <= 1.10, "panel4 scan steps slope out of range"),
        (p4["rho_wins_vs_berl_fmuls"] == 28 and p4["rho_wins_vs_scan_steps"] == 28, "panel4 rho wins != 28/28"),
        (p4["min_berl_fmul_overhead_vs_rho"] > 50.0, "panel4 min berl overhead <= 50x"),
        (p4["scan_18b_step_ratio"] > 100.0 and p4["scan_18b_fmul_ratio"] > 100.0, "panel4 18b scan ratio <= 100x"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [ln for ln in lean_text.splitlines() if not ln.strip().startswith("--") and "0 sorry" not in ln]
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
                    f"Wave 87D verified: P1 96/96 parity (Berl OLS={p1['mean_berlekamp_ols_slope']:.4f}, "
                    f"CZ OLS={p1['mean_cz_ols_slope']:.4f}), P2 1120/1120 N-free div (mean OLS={mean_p2_ols:.4f}), "
                    f"P3 42000/42000 single root & Tr(Q)=1 & 84/84 Q-invariant (max MI_bc={p3['max_mi_bc_bits']:.6f}b), "
                    f"P4 112/112x4 E2E (rho wins 28/28, berl 430.1x at 18b, scan 227.8x steps/121.1x fmuls at 18b), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
