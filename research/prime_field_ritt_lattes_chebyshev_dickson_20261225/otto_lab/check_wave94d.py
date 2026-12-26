"""Pinned Otto certificate checker for Wave 94D
(PRIME-RITT-LATTES-CHEBYSHEV-DICKSON-COMMUTING-EC-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-ritt-lattes-chebyshev-dickson-wall/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 20/20 T_2 Z[i] IC & 20/20 T_2 rho verified, 2,000/2,000 commutation &
     2,000/2,000 covering checks, OLS(trials) < 0.32 and OLS(total_ops) < 0.32 << 0.50.
   - Panel 2: 20/20 F_p^* IC & 20/20 F_p^* rho verified, 20/20 Kozen-Landau D_6 & x^6
     decompositions, OLS(trials) < 0.32 << 0.50.
   - Panel 3: 28 cold curves, 280/280 Lattes commutation, 112/112 gcd(phi_k, psi_k^2)==1,
     112/112 deg(psi_k^2)==k^2-1 ([3,8,15,24]), 28/28 Delta!=0 / squarefree / Bezout L_2,
     28,000 lift targets, 0/28 Chebyshev curves, max |Z_AUC| < 2.5, max MI_bc <= 0.0005 bits.
   - Panel 4: 112/112 cold EC W=16 <-1>-Pollard rho (OLS in [0.42, 0.58]), 0/28 cold
     Chebyshev lift probe solves, 0/28 cold Ritt poly decomposition probe solves.
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/RittLattesChebyshevDicksonEcWall.lean.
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
        / "20261225-prime-ritt-lattes-chebyshev-dickson-wall"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "RittLattesChebyshevDicksonEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or RittLattesChebyshevDicksonEcWall.lean",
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
        (p1["total_primes"] == 20 and p1["t2_ic_verified"] == 20 and p1["t2_rho_verified"] == 20, "panel1 verification != 20/20"),
        (p1["commutation_passed"] == 2000 and p1["covering_passed"] == 2000, "panel1 commutation/covering != 2000/2000"),
        (p1["ols_slope_ic_trials"] < 0.32 and p1["ols_slope_ic_total_ops"] < 0.32, "panel1 T_2 IC OLS >= 0.32"),
        (p2["total_primes"] == 20 and p2["fp_ic_verified"] == 20 and p2["fp_rho_verified"] == 20, "panel2 F_p^* verification != 20/20"),
        (p2["kozen_landau_d6_verified"] == 20 and p2["kozen_landau_x6_verified"] == 20, "panel2 Kozen-Landau != 20/20"),
        (p2["ols_slope_ic_trials"] < 0.32, "panel2 F_p^* IC OLS >= 0.32"),
        (p3["cold_curves"] == 28 and p3["lattes_commutation_passed"] == 280, "panel3a commutation != 280/280"),
        (p3["lattes_coprime_passed"] == 112 and p3["lattes_degree_passed"] == 112, "panel3a coprime/degree != 112/112"),
        (p3["denom_degrees_k2_to_5"] == [3, 8, 15, 24], "panel3a denom degrees mismatch"),
        (p3["disc_nonzero_passed"] == 28 and p3["squarefree_4branch_passed"] == 28 and p3["bezout_l2_passed"] == 28, "panel3c branch/bezout != 28/28"),
        (p3["lift_total_targets"] == 28000 and p3["curves_satisfying_chebyshev"] == 0, "panel3b lift check failed"),
        (p3["lift_max_abs_auc_z"] < 2.5 and p3["lift_max_mi_bc_bits"] <= 0.0005, "panel3b leakage gate failed"),
        (p4["cold_rho_verified"] == 112 and 0.42 <= p4["cold_rho_ols_slope"] <= 0.58, "panel4 cold EC rho gate failed"),
        (p4["cold_chebyshev_lift_probe_solves"] == 0 and p4["cold_ritt_poly_decomp_probe_solves"] == 0, "panel4 cold probe solves != 0"),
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
                    f"Wave 94D verified: P1 20/20 T_2 Z[i] IC (2000/2000 comm+cov, OLS={p1['ols_slope_ic_trials']:.4f} trials / {p1['ols_slope_ic_total_ops']:.4f} total vs rho {p1['ols_slope_t2_rho_ops']:.4f}), "
                    f"P2 20/20 F_p^* IC (OLS={p2['ols_slope_ic_trials']:.4f} vs rho {p2['ols_slope_fp_rho_ops']:.4f}) & 20/20 Kozen-Landau, "
                    f"P3 28 cold EC (280/280 comm, 112/112 gcd=1 & deg k^2-1, 28/28 Bezout/4-branch g=1, 0/28 Cheb, max|Z|={p3['lift_max_abs_auc_z']:.2f}, MI={p3['lift_max_mi_bc_bits']:.6f}b), "
                    f"P4 112/112 cold EC rho (OLS={p4['cold_rho_ols_slope']:.4f}, S={p4['cold_rho_mean_s']:.3f}, 0/28 probes), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
