"""Pinned Otto certificate checker for Wave 92A (PRIME-SUM-PRODUCT-BOURGAIN-KATZ-TAO-ADDITIVE-COMB-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-sum-product-bsg-additive-energy/results.json.
2. All preregistered Panel 1-4 quantitative invariants:
   - Panel 1: 60/60 exact F_p^+ AP, 60/60 exact F_p^* GP, 60/60 exact EC AP, 60/60 distinct X(A_AP).
   - Panel 2: 24/24 planted BSG core extraction & live verified recovery, E_E/(2M^2) > 5.0,
     min max_diff >= 63, both OLS total & online ops30 slopes < 0.25.
   - Panel 3: 336/336 cold factor bases across 28 curves verify Cauchy-Schwarz >= 1.000000,
     mean E_E/E_rand in [0.95, 1.05], and 0/336 BSG popular-difference hits.
   - Panel 4: 112/112 cold W=16 Pollard rho solves verified (OLS in [0.45, 0.56], RAM < 2048 B),
     0/28 cold small_x BSG solves, 0/28 cold smooth_13 BSG solves.
3. Exact SHA-256, public theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/SumProductAdditiveCombBsgEcWall.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-sum-product-bsg-additive-energy" / "results.json"
    lean_path = study_dir / "lean" / "SumProductAdditiveCombBsgEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or SumProductAdditiveCombBsgEcWall.lean"}))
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
        (p1["total_primes"] == 20 and p1["total_instances"] == 60, "panel1 counts != 20/60"),
        (p1["exact_fp_ap_verified"] == 60 and p1["exact_fp_gp_verified"] == 60, "panel1 AP/GP != 60/60"),
        (p1["exact_ec_ap_verified"] == 60 and p1["x_distinct_verified"] == 60, "panel1 EC-AP/X != 60/60"),
        (p2["total_curves"] == 24 and p2["verified_solves"] == 24 and p2["core_extracted"] == 24, "panel2 planted != 24/24"),
        (p2["min_energy_over_2m2"] > 5.0 and p2["min_max_diff_mult"] >= 63, "panel2 energy/diff below floor"),
        (p2["ols_total_ops30"]["slope"] < 0.25 and p2["ols_online_ops30"]["slope"] < 0.25, "panel2 OLS >= 0.25"),
        (p3["total_curves"] == 28 and p3["total_factor_bases"] == 336, "panel3 counts != 28/336"),
        (p3["cauchy_schwarz_verified"] == 336 and p3["min_cs_product"] >= 1.0, "panel3 Cauchy-Schwarz failure"),
        (0.95 <= p3["mean_energy_ratio"] <= 1.05, "panel3 mean energy ratio outside [0.95, 1.05]"),
        (p3["popular_diff_hits"] == 0, "panel3 popular_diff_hits != 0"),
        (p4["cold_rho_total"] == 112 and p4["cold_rho_verified"] == 112, "panel4 rho != 112/112"),
        (0.45 <= p4["cold_rho_ols_ops30"]["slope"] <= 0.56, "panel4 rho OLS outside [0.45, 0.56]"),
        (p4["cold_rho_max_peak_bytes"] < 2048, "panel4 rho peak bytes >= 2048"),
        (p4["cold_small_x_bsg_solved"] == 0 and p4["cold_smooth_x_bsg_solved"] == 0, "panel4 cold BSG solved != 0"),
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
    if thm_count < 120 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 92A verified: P1 60/60 exact AP/GP/EC-AP, P2 24/24 planted BSG "
                    f"(E/(2M^2)={p2['mean_energy_over_2m2']:.2f}x, OLS_on={p2['ols_online_ops30']['slope']:.4f}), "
                    f"P3 336/336 CS & E/E_rand={p3['mean_energy_ratio']:.4f} (0/336 pop hits), "
                    f"P4 112/112 rho (OLS={p4['cold_rho_ols_ops30']['slope']:.4f}, {p4['cold_rho_max_peak_bytes']} B) vs 0/28 cold BSG, "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
