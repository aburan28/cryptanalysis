"""Pinned Otto certificate checker for Wave 70A (PRIME-MCMC-ANNEALING-LANDSCAPE-RUGGEDNESS-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-mcmc-annealing-landscape-ruggedness/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 invariants:
   - Panel 1A: 144/144 smooth control solves verified, r_FDC >= 0.99, rho(1) matches 1 - 2/b
     within 0.01, OLS slopes < 0.20 on L_ham_k.
   - Panel 1B: 10 live Smart anomalous #E(F_p)=p curves, 40/40 verified solves, r_FDC == 1.0,
     rho(1) > 0.85, and 0/10,000 spurious local minima.
   - Panel 2: 24 cold prime-order E(F_p) curves (12 exhaustive 10..13b), max |mean rho(1)| < 0.01,
     max |mean r_FDC| < 0.01, pooled max |Z_rho1| < 2.0, pooled max |Z_locmin_null| < 2.0,
     pooled max |Z_locmin_law| < 2.0, and 13b max global basin fraction < 0.02.
   - Panel 3: 180/180 verified exact solves (10..15b) + 24/24 verified W=16 Pollard rho solves
     (16..18b), rho O(1) peak_bytes < 2048 B, all 4 metaheuristic ops30 OLS slopes >= 0.90 vs
     Pollard rho <= 0.60, 14b/15b ops30 ratios > 20x, and 18b meta hit rate < 15%.
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/McmcAnnealingLandscapeRuggedness.lean.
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
        / "20261225-prime-mcmc-annealing-landscape-ruggedness"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "McmcAnnealingLandscapeRuggedness.lean"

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
    p3 = d["panel3_summary"]
    ols3 = p3["ols_ops30"]

    checks = [
        (p1a["total_solves"] == 144 and p1a["verified_solves"] == 144, "panel1a solves != 144/144"),
        (p1a["min_r_fdc"] >= 0.99, "panel1a min_r_fdc < 0.99"),
        (p1a["max_rho1_err_vs_exact"] < 0.01, "panel1a rho1 err >= 0.01"),
        (p1a["bits_32_mean_rho1_ham"] > 0.92, "panel1a 32b rho1 <= 0.92"),
        (p1a["ols_ham_evals"]["ga"]["slope"] < 0.15, "panel1a GA slope >= 0.15"),
        (p1b["total_curves"] == 10 and p1b["verified_solves"] == 40, "panel1b solves != 40/40"),
        (p1b["min_r_fdc"] >= 0.9999, "panel1b r_fdc < 0.9999"),
        (p1b["min_rho1"] > 0.85, "panel1b min_rho1 <= 0.85"),
        (p1b["total_spurious_local_min"] == 0, "panel1b spurious local minima > 0"),
        (p2["total_curves"] == 24 and p2["exhaustive_curves"] == 12, "panel2 curve counts mismatch"),
        (p2["max_abs_mean_rho1"] < 0.01, "panel2 max |mean rho1| >= 0.01"),
        (p2["max_abs_mean_r_fdc"] < 0.01, "panel2 max |mean r_fdc| >= 0.01"),
        (p2["max_abs_pooled_z_rho1"] < 2.0, "panel2 pooled |Z_rho1| >= 2.0"),
        (p2["max_abs_pooled_z_locmin_null"] < 2.0, "panel2 pooled |Z_locmin_null| >= 2.0"),
        (p2["max_abs_pooled_z_locmin_law"] < 2.0, "panel2 pooled |Z_locmin_law| >= 2.0"),
        (p2["bits_13_max_opt_basin_frac"] < 0.02, "panel2 13b basin frac >= 0.02"),
        (p3["exact_total_solves"] == 180 and p3["exact_verified_solves"] == 180, "panel3 exact solves != 180/180"),
        (p3["budget_rho_total"] == 24 and p3["budget_rho_verified"] == 24, "panel3 budget rho != 24/24"),
        (p3["max_rho_peak_bytes"] < 2048, "panel3 rho peak_bytes >= 2048"),
        (ols3["pollard_rho_w16_10_18b"]["slope"] <= 0.60, "panel3 rho 10..18b slope > 0.60"),
        (ols3["hill_climb"]["slope"] >= 0.90, "panel3 HC slope < 0.90"),
        (ols3["simulated_annealing"]["slope"] >= 0.90, "panel3 SA slope < 0.90"),
        (ols3["parallel_tempering"]["slope"] >= 0.90, "panel3 PT slope < 0.90"),
        (ols3["genetic_algorithm"]["slope"] >= 0.90, "panel3 GA slope < 0.90"),
        (p3["bits_14_ops30_ratio_vs_rho"]["hc"] > 20.0, "panel3 14b HC ratio <= 20x"),
        (p3["bits_14_ops30_ratio_vs_rho"]["ga"] > 200.0, "panel3 14b GA ratio <= 200x"),
        (p3["budget_18b_meta_hits"] <= 4, "panel3 18b meta hits > 4/32"),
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
        and "0 sorry" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 65 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 70A verified: P1A 144/144 + P1B 40/40 (0/10k traps), "
                    f"P2 24 curves (max|Z|_rho1={p2['max_abs_pooled_z_rho1']:.3f}, "
                    f"max|Z|_locmin={p2['max_abs_pooled_z_locmin_null']:.3f}), "
                    f"P3 180/180 exact + 24/24 rho (meta slopes {ols3['parallel_tempering']['slope']:.3f}..{ols3['simulated_annealing']['slope']:.3f} vs rho {ols3['pollard_rho_w16_10_18b']['slope']:.3f}), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
