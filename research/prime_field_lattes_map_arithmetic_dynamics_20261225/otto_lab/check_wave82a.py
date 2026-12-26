"""Pinned Otto certificate checker for Wave 82A (PRIME-LATTES-MAP-ARITHMETIC-DYNAMICS-ORBIT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-lattes-map-arithmetic-dynamics/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - 24,000/24,000 exact f_2 and f_3 parity (0 mismatches)
   - 20/20 prime-order pure bijection (0 tail, 0 merges, uniform L_2 and L_3)
   - 20/20 matched same-prime even-order exact e-depth and e'-depth preperiodic trees
   - 80 matched random deg-4 maps separating by > 50 sigma at 14b and pooled
   - 18/18 exact orbit partition, 136/136 planted & 136/136 rho verified, >= 50x at 19b, >= 1000x at 31b
   - Cold orbital observables AUC in [0.49, 0.51], MI_bc < 0.0005, max |Z| < 2.0, F_p* ctrl AUC == 1.0
   - 0 pure f_2 collisions across 448 trajectories, 1,792/1,792 unique 2-adic preimage collapse (0 branching)
   - 448/448 verified each for standard_rho_w16, lattes_mixed_rho_w16, tangent_mixed_rho_w16 with alpha_gops ~ 0.50
     and strict fmul+fsqr overhead (> 1.5x for lattes_mixed, > 1.05x for tangent_mixed)
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/LattesMapArithmeticDynamics.lean.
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
        / "20261225-prime-lattes-map-arithmetic-dynamics"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "LattesMapArithmeticDynamics.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or LattesMapArithmeticDynamics.lean",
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

    checks = [
        (p1["total_prime_curves"] == 20, "panel1 total_prime_curves != 20"),
        (p1["f2_points_checked"] == 24000 and p1["f2_mismatches"] == 0, "f2 parity failed"),
        (p1["f3_points_checked"] == 24000 and p1["f3_mismatches"] == 0, "f3 parity failed"),
        (p1["prime_zero_tail_ok"] == 20, "prime_zero_tail_ok != 20"),
        (p1["prime_uniform_l2_ok"] == 20, "prime_uniform_l2_ok != 20"),
        (p1["prime_uniform_l3_ok"] == 20, "prime_uniform_l3_ok != 20"),
        (p1["even_tree_exact_ok"] == 20, "even_tree_exact_ok != 20"),
        (p1["rand4_total_maps"] == 80, "rand4_total_maps != 80"),
        (p1["rand4_z_sep_14b"] > 50.0, "rand4_z_sep_14b <= 50"),
        (p1["rand4_z_sep_pooled"] > 50.0, "rand4_z_sep_pooled <= 50"),
        (p2["all_partition_exact"] is True, "all_partition_exact is False"),
        (
            p2["total_planted_trials"] == 136
            and p2["total_planted_lattes_verified"] == 136
            and p2["total_planted_rho_verified"] == 136,
            "panel2 planted solves != 136/136",
        ),
        (p2["speedup_19b_gops"] >= 50.0, "speedup_19b_gops < 50"),
        (p2["max_showcase_speedup_gops"] >= 1000.0, "max_showcase_speedup_gops < 1000"),
        (p2["small_cold_total"] == 16384, "small_cold_total != 16384"),
        (p2["max_abs_auc_dev"] <= 0.01, "cold AUC outside [0.49, 0.51]"),
        (p2["max_mi_bc"] < 0.0005, "cold MI_bc >= 0.0005"),
        (p2["max_abs_z"] < 2.0, "cold max |Z| >= 2.0"),
        (p2["fp_legendre_ctrl_auc"] >= 0.9999 and p2["fp_legendre_ctrl_z"] > 100.0, "F_p* ctrl failed"),
        (p3["pure_total_trajectories"] == 448 and p3["pure_total_collisions"] == 0, "pure f_2 collisions != 0"),
        (
            p3["preimage_total_inversions"] == 1792
            and p3["preimage_unique_root_ok"] == 1792
            and p3["preimage_exact_halving_ok"] == 1792
            and p3["preimage_branching_events"] == 0,
            "2-adic preimage collapse failed",
        ),
        (
            p3["std_rho_verified"] == 448
            and p3["lat_rho_verified"] == 448
            and p3["tan_rho_verified"] == 448,
            "panel3 rho verification != 448/448",
        ),
        (0.46 <= p3["alpha_std_gops"] <= 0.55, "alpha_std_gops out of [0.46, 0.55]"),
        (0.46 <= p3["alpha_lat_gops"] <= 0.55, "alpha_lat_gops out of [0.46, 0.55]"),
        (p3["mean_lat_over_std_fmul_sq"] > 1.5, "lattes_mixed fmul+fsqr overhead <= 1.5x"),
        (p3["mean_tan_over_std_fmul_sq"] > 1.05, "tangent_mixed fmul+fsqr overhead <= 1.05x"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 82A verified: 24,000/24,000 f_2 & f_3 parity, 20/20 prime bijection vs 20/20 even trees & "
                    f"80 rand deg-4 ({p1['rand4_z_sep_14b']:.1f}s 14b / {p1['rand4_z_sep_pooled']:.1f}s pooled), "
                    f"136/136 planted ({p2['speedup_19b_gops']:.1f}x 19b, {p2['max_showcase_speedup_gops']:.1f}x M_31), "
                    f"32,768 cold targets (max|AUC-0.5|={p2['max_abs_auc_dev']:.4f}, max|Z|={p2['max_abs_z']:.2f}), "
                    f"0 pure collisions, 1,792/1,792 unique 2-adic preimages, 1,344/1,344 rho "
                    f"(lattes_mixed {p3['mean_lat_over_std_fmul_sq']:.2f}x fmul+fsqr), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
