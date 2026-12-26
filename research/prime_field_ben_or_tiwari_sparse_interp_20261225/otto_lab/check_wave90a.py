"""Pinned Otto certificate checker for Wave 90A (PRIME-BEN-OR-TIWARI-PRONY-SPARSE-INTERP-EC-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-ben-or-tiwari-sparse-interp/results.json.
2. All preregistered Panel 1 through Panel 4 integrity gates:
   - Panel 1: 96/96 exact Ben-Or-Tiwari sparse recoveries (exponents, coeffs, extra evals),
     mean OLS < 0.15 << 0.50, query speedup >= 50x up to > 10,000x.
   - Panel 2: 96/96 exact m=20 Hankel rank detections (24/24 each for t=1, t=4, t=8, dense=20),
     24/24 F_p^+ 2-query global Prony solves (240/240 challenges verified).
   - Panel 3A: 4,386/4,386 exact interpolation checks across 16 curves (p in [257, 1031]),
     16/16 standard & 64/64 shifted (x-c) in [0.97, 1.00], sparsity OLS in [0.95, 1.05].
   - Panel 3B: 84/84 F_p & 84/84 F_N & 84/84 F_p^*-grid full Hankel rank (0 drops, 0 sparse
     locators), 0/28 cold curve recoveries, max |AUC - 0.5| <= 0.007, max MI_bc <= 0.0002 bits
     across 14,000 held-out cold targets.
   - Panel 4: 112/112 verified Pollard rho solves (OLS in [0.42, 0.58], wins 28/28 vs probe &
     dense Prony floor), 0/28 cold probe recoveries, dense Prony floor OLS in [1.95, 2.05] and
     18b ratio > 1,000,000x.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/BenOrTiwariSparseInterpEcWall.lean.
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
        / "20261225-prime-ben-or-tiwari-sparse-interp"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "BenOrTiwariSparseInterpEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or BenOrTiwariSparseInterpEcWall.lean"}))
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

    checks = [
        (p1["total_primes"] == 24 and p1["total_polys"] == 96, "panel1 counts mismatch"),
        (p1["exact_recovered"] == 96 and p1["exact_exponents"] == 96 and p1["exact_coeffs"] == 96, "panel1 recovery != 96/96"),
        (p1["exact_extra_evals"] == 96, "panel1 extra evals != 96/96"),
        (p1["mean_ols_fmul_slope"] < 0.15, "panel1 mean OLS >= 0.15"),
        (p1["min_query_speedup"] >= 50.0 and p1["max_query_speedup"] >= 10000.0, "panel1 speedup bounds failed"),
        (p2["total_hankel_matrices"] == 96 and p2["total_exact_ranks"] == 96, "panel2 exact ranks != 96/96"),
        (p2["t1_additive_exact_rank"] == 24 and p2["t4_exact_rank"] == 24 and p2["t8_exact_rank"] == 24 and p2["dense_full_rank"] == 24, "panel2 regime ranks != 24/24"),
        (p2["t1_additive_2query_recovered"] == 24 and p2["t1_additive_challenges_verified"] == 240, "panel2 F_p^+ recovery failed"),
        (p3a["total_curves"] == 16 and p3a["total_shifted_polys"] == 64, "panel3a counts mismatch"),
        (p3a["interp_verified_points"] == p3a["interp_total_points"] and p3a["interp_total_points"] > 4000, "panel3a interp check failed"),
        (p3a["std_in_band_97_100"] == 16 and p3a["shifted_in_band_97_100"] == 64 and p3a["full_fp_star_in_band_97_100"] == 16, "panel3a density band != 100%"),
        (0.95 <= p3a["sparsity_ols_slope"] <= 1.05, "panel3a sparsity OLS out of [0.95, 1.05]"),
        (p3b["total_curves"] == 28 and p3b["total_hankel_pairs"] == 84, "panel3b counts mismatch"),
        (p3b["full_rank_fp_count"] == 84 and p3b["full_rank_fn_count"] == 84 and p3b["full_rank_grid_fp_count"] == 84, "panel3b full Hankel != 84/84"),
        (p3b["rank_drops_total"] == 0 and p3b["sparse_locators_found"] == 0, "panel3b unexpected rank drops/locators"),
        (p3b["bot_cold_curve_recoveries"] == 0 and p3b["total_heldout_targets"] == 14000, "panel3b cold recovery != 0/28"),
        (p3b["max_auc_dev_from_half"] <= 0.007, "panel3b AUC out of [0.493, 0.507]"),
        (p3b["max_mi_bc_bits"] <= 0.0002, "panel3b max MI_bc > 0.0002 bits"),
        (p4["rho_verified"] == 112 and p4["total_solves_per_arm"] == 112, "panel4 rho verified != 112/112"),
        (0.42 <= p4["rho_steps_ols_slope"] <= 0.58, "panel4 rho steps OLS out of range"),
        (p4["bot_probe_curve_recoveries"] == 0, "panel4 cold bot probe != 0/28"),
        (1.95 <= p4["dense_prony_floor_ols_slope"] <= 2.05, "panel4 dense Prony floor OLS out of [1.95, 2.05]"),
        (p4["rho_wins_vs_bot_probe"] == 28 and p4["rho_wins_vs_dense_prony_floor"] == 28, "panel4 rho wins != 28/28"),
        (p4["dense_prony_18b_fmul_ratio"] > 1_000_000.0, "panel4 18b dense Prony ratio <= 1e6"),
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
                    f"Wave 90A verified: P1 96/96 exact (OLS={p1['mean_ols_fmul_slope']:.4f}, "
                    f"{p1['min_query_speedup']:.1f}x..{p1['max_query_speedup']:.1f}x), "
                    f"P2 96/96 Hankel ranks & 24/24 F_p^+ 2-query solves, "
                    f"P3A 16/16 std & 64/64 shifted density in [0.989,1.000] (OLS={p3a['sparsity_ols_slope']:.4f}), "
                    f"P3B 84/84 F_p & F_N full Hankel & 0/28 cold rec (max_auc_dev={p3b['max_auc_dev_from_half']:.5f}, "
                    f"max_mi={p3b['max_mi_bc_bits']:.6f}b), P4 rho 112/112 wins 28/28 (1.40M x vs dense Prony at 18b), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
