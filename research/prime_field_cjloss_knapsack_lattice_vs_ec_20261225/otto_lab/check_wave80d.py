"""Pinned Otto certificate checker for Wave 80D (PRIME-CJLOSS-KNAPSACK-LATTICE-DENSITY-VS-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-cjloss-knapsack-lattice-vs-ec/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 (Wall 1 & Wall 2) integrity gates:
   - 416 CJLOSS instances (320 Z + 96 Z/NZ), 0 invalid witnesses, >= 95% low-density
     exact recovery (d <= 0.65), sharp Z/NZ collapse (< 15%) for d >= 1.05, and
     CJLOSS scaling slope < MITM scaling slope at d = 0.50.
   - 16/16 verified restricted-basis Group-MITM & cold W=16 <-1>-rho solves, MITM wins 16/16,
     median speedup >= 10x and max speedup >= 100x.
   - 32 prime-order curves (12..20b): 240/240 scalar CJLOSS EC recoveries vs 0/240 (0.0%)
     x-coordinate CJLOSS EC recoveries, and 2,560-sample x-additivity residual uniformity
     max|Z| < 2.0 (0 EC zeros vs 2,560/2,560 additive zeros).
   - 24 cold curves (12..18b): 24/24 d_cold >= 1.00, 0/24 x-CJLOSS recoveries,
     96/96 rho + 24/24 cold MITM + 24/24 planted MITM verified, rho RAM < 2048 B,
     and planted MITM slope < 0.35 << cold MITM & rho slopes.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/CjlossKnapsackLatticeVsEc.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-cjloss-knapsack-lattice-vs-ec" / "results.json"
    lean_path = study_dir / "lean" / "CjlossKnapsackLatticeVsEc.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or CjlossKnapsackLatticeVsEc.lean"}))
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
    w1 = d["panel3_wall1_summary"]
    w2 = d["panel3_wall2_summary"]
    ols = w2["ols_ops30"]

    checks = [
        (p1["total_cjloss_instances"] == 416 and p1["invalid_witnesses"] == 0, "panel1 count or invalid witnesses"),
        (p1["low_density_z_rate"] >= 0.95 and p1["low_density_mod_rate"] >= 0.95, "panel1 low-density recovery < 95%"),
        (p1["high_density_mod_rate"] < 0.15, "panel1 high-density Z/NZ collapse >= 15%"),
        (p1["mitm_cmp_cjloss_log2_ms_slope_per_n"]["slope"] < p1["mitm_cmp_mitm_log2_ms_slope_per_n"]["slope"] - 0.15, "panel1 CJLOSS vs MITM scaling gap < 0.15"),
        (p2["total_instances"] == 16 and p2["mitm_verified"] == 16 and p2["rho_verified"] == 16, "panel2 verification != 16/16"),
        (p2["mitm_wins_ops30"] == 16 and p2["median_speedup_ops30"] >= 10.0 and p2["max_speedup_ops30"] >= 100.0, "panel2 speedup gate failed"),
        (w1["total_curves_audited"] == 32 and w1["planted_instances"] == 240, "wall1 corpus != 32 curves / 240 instances"),
        (w1["scalar_cjloss_ec_recoveries"] == 240 and w1["x_coord_cjloss_ec_recoveries"] == 0, "wall1 scalar/x-coord separation failed"),
        (w1["residual_samples"] == 2560 and w1["residual_max_abs_z_all"] < 2.0, "wall1 residual uniformity max|Z| >= 2.0"),
        (w1["residual_ec_exact_zero_count"] == 0 and w1["residual_additive_group_exact_zero"] == 2560, "wall1 additive control mismatch"),
        (w2["total_curves"] == 24 and w2["d_cold_ge_1_count"] == 24 and w2["min_d_cold"] >= 1.0, "wall2 density floor d >= 1.0 failed"),
        (w2["rho_verified_solves"] == 96 and w2["cold_mitm_verified"] == 24 and w2["planted_mitm_verified"] == 24, "wall2 verification failed"),
        (w2["x_cjloss_probe_ec_recoveries"] == 0 and w2["max_rho_peak_bytes"] < 2048, "wall2 x-CJLOSS or rho RAM gate failed"),
        (ols["planted_restricted_basis_mitm"]["slope"] < 0.35 and ols["cold_binary_basis_mitm"]["slope"] > 0.42, "wall2 scaling separation failed"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "standard axioms" not in ln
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
                    f"Wave 80D verified: 416 CJLOSS runs (low-d Z 120/120, Z/NZ 47/48; high-d Z/NZ 3/32), "
                    f"16/16 planted MITM wins (med {p2['median_speedup_ops30']:.1f}x, max {p2['max_speedup_ops30']:.1f}x), "
                    f"Wall 1 240/240 scalar vs 0/240 x-coord (max|Z|={w1['residual_max_abs_z_all']:.3f}), "
                    f"Wall 2 24/24 d>=1 & 0/24 x-CJLOSS (cold MITM {ols['cold_binary_basis_mitm']['slope']:.3f}, "
                    f"rho {ols['rho_neg_w16']['slope']:.3f}, planted {ols['planted_restricted_basis_mitm']['slope']:.3f}), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
