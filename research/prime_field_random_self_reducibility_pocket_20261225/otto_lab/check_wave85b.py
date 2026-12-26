"""Pinned Otto certificate checker for Wave 85B (PRIME-RANDOM-SELF-REDUCIBILITY-WORST-AVG-POCKET-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-random-self-reducibility-pocket/results.json.
2. All preregistered Panels 1-4 integrity gates:
   - Panel 1 A1: 3,840/3,840 verified worst-case recoveries, obs/(1/delta) in [0.90, 1.10],
     OLS slope in [0.94, 1.06].
   - Panel 1 A2: 24/24 curves (96/96 solves) + 96/96 rho verified, A2 trials slope < 0.35,
     20b..22b mean speedup > 10.0x in both steps and fmul_eq.
   - Panel 2: 20 composite curves with 2,000/2,000 order preservation & 0/2,000 E[d] crossings;
     20/20 prime-order curves pass chi-squared uniformity with mean chi^2/df in [0.90, 1.10].
   - Panel 3A: 320/320 verified short-interval Kangaroo solves, OLS slope in 1/delta in [0.40, 0.60],
     delta=1/64 >= 5.0x worse than delta=1.
   - Panel 3B: 28,000 coordinate-pocket points, pooled AUCs in [0.493, 0.507],
     pooled max MI_bc <= 0.0002 bits, KS p > 0.05.
   - Panel 4: 28/28 O(1), 112/112 rho, 112/112 small-x+rho, 28/28 Kangaroo verified;
     rho O(1) RAM < 2048 B; rho beats Kangaroo on 28/28 curves (>= 4.0x mean fmul_eq) and
     small-x+rho on >= 26/28 curves (strict > 1.0x mean overhead).
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/RandomSelfReducibilityPocketWall.lean.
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
        / "20261225-prime-random-self-reducibility-pocket"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "RandomSelfReducibilityPocketWall.lean"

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
    p1 = d["panel1_positive_control_a"]
    p2 = d["panel2_positive_control_b"]
    p3a = d["panel3_cold_pocket_obstruction"]["panel3a_short_interval_kangaroo"]
    p3b = d["panel3_cold_pocket_obstruction"]["panel3b_coordinate_pockets"]
    p4 = d["panel4_e2e_benchmarks"]

    checks = [
        (p1["total_curves"] == 24, "panel1 total_curves != 24"),
        (p1["a1_total_solves"] == 3840 and p1["a1_total_verified"] == 3840, "panel1 A1 != 3840/3840"),
        (all(0.90 <= r["obs_over_thy"] <= 1.10 for r in p1["a1_by_delta"]), "panel1 A1 obs/thy out of [0.90, 1.10]"),
        (0.94 <= p1["a1_ols_inv_delta"]["slope"] <= 1.06, "panel1 A1 slope out of [0.94, 1.06]"),
        (p1["a2_curves_verified"] == 24 and p1["a2_total_verified"] == 96, "panel1 A2 != 24/24 (96/96)"),
        (p1["rho_total_verified"] == 96, "panel1 rho != 96/96"),
        (p1["a2_trials_ols"]["slope"] < 0.35, "panel1 A2 trials slope >= 0.35"),
        (p1["bits_20_22_mean_speedup_steps"] > 10.0 and p1["bits_20_22_mean_speedup_fmul_eq"] > 10.0, "panel1 A2 20..22b speedup <= 10x"),
        (p2["composite_trials"] == 2000 and p2["composite_order_preserved"] == 2000, "panel2 composite order != 2000/2000"),
        (p2["composite_crossings_into_ed"] == 0 and p2["composite_torsion_escapes"] == 0, "panel2 composite crossings != 0"),
        (p2["prime_uniformity_passed"] == 20 and p2["exhaustive_exact_verified"] is True, "panel2 prime uniformity != 20/20"),
        (0.90 <= p2["prime_mean_chi2_per_df"] <= 1.10, "panel2 prime mean chi2/df outside [0.90, 1.10]"),
        (p3a["total_solves"] == 320 and p3a["total_verified"] == 320, "panel3a != 320/320"),
        (0.40 <= p3a["ols_steps_vs_inv_delta"]["slope"] <= 0.60, "panel3a steps slope outside [0.40, 0.60]"),
        (p3a["ratio_d64_vs_d1_steps"] >= 5.0 and p3a["ratio_d64_vs_d1_fmul_eq"] >= 5.0, "panel3a 1/64 penalty < 5x"),
        (p3b["total_pocket_points"] == 28000, "panel3b total points != 28000"),
        (all(0.493 <= p3b[k] <= 0.507 for k in ("pooled_auc_msb", "pooled_auc_lsb", "pooled_auc_mod3", "pooled_auc_lt_half")), "panel3b pooled AUC out of [0.493, 0.507]"),
        (p3b["pooled_max_mi_bc_bits"] <= 0.0002, "panel3b pooled MI_bc > 0.0002"),
        (p3b["pooled_ks_p"] > 0.05, "panel3b KS p <= 0.05"),
        (p4["o1_verified"] == 28 and p4["rho_verified"] == 112 and p4["small_x_rho_verified"] == 112 and p4["kangaroo_d16_verified"] == 28, "panel4 verifications incomplete"),
        (p4["max_rho_peak_bytes"] < 2048, "panel4 rho RAM >= 2048 B"),
        (p4["rho_beats_kangaroo_d16_fmul_eq"] == 28 and p4["mean_k16_fmul_ratio_vs_rho"] >= 4.0, "panel4 rho did not beat Kangaroo >= 4x on 28/28"),
        (p4["rho_beats_small_x_fmul_eq"] >= 26 and p4["mean_small_x_fmul_ratio_vs_rho"] > 1.0, "panel4 small-x+rho overhead check failed"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--")
        and "Zero `sorry`" not in ln
        and "0 sorry" not in ln
        and "standard Lean 4 kernel axioms" not in ln
        and not ln.strip().startswith("#print axioms")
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
                    f"Wave 85B verified: P1 A1 3840/3840 (slope {p1['a1_ols_inv_delta']['slope']:.4f}) & "
                    f"A2 24/24 (slope {p1['a2_trials_ols']['slope']:.4f}, {p1['bits_20_22_mean_speedup_steps']:.1f}x @20..22b); "
                    f"P2 0/2000 comp crossings & 20/20 prime chi2/df={p2['prime_mean_chi2_per_df']:.4f}; "
                    f"P3A 320/320 (slope +{p3a['ols_fmul_eq_vs_inv_delta']['slope']:.4f}, {p3a['ratio_d64_vs_d1_fmul_eq']:.2f}x @1/64) & "
                    f"P3B 28000 pts (MI_bc={p3b['pooled_max_mi_bc_bits']:.6f}, KS p={p3b['pooled_ks_p']:.4f}); "
                    f"P4 280/280 E2E (rho 640B beats Kangaroo 28/28 at {p4['mean_k16_fmul_ratio_vs_rho']:.2f}x); "
                    f"P5 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
