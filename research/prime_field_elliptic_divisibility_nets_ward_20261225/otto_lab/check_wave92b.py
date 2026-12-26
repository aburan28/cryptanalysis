"""Pinned Otto certificate checker for Wave 92B
(PRIME-ELLIPTIC-DIVISIBILITY-NETS-STANGE-WARD-EC-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-elliptic-divisibility-nets-ward/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 24/24 prime-order curves, 480/480 Ward checks, 240/240 coord checks,
     24/24 Shipsey parity (OLS < 0.15 vs linear scan ~ 1.0), 24/24 W_N == 0 mod p.
   - Panel 2A: 16/16 k=2 Stange=Miller, 16/16 bilinearity, 16/16 verified T_2 IC solves,
     OLS < 0.35 << 0.50.
   - Panel 2B: 37a1 over-Z 65/65 Ward, 25/25 2^(k^2-1) gauge, R^2 > 0.995, 23/23 O(1) rec.
   - Panel 3A: 16/16 rank=N (0 small sub-periods), 16/16 quasi-periodicity,
     BM min(L/N) >= 0.50, OLS in [0.95, 1.05], R^2 > 0.999.
   - Panel 3BC: 280/280 gauge Ward/ratio/c=-1, 28,000/28,000 F_p net identity & trivial
     reduced pairing, max|Z_AUC| < 2.5, max MI_bc <= 0.0002 bits.
   - Panel 4: 112/112 cold W=16 <-1>-Pollard rho (OLS in [0.42, 0.58]),
     0/28 cold EDS ratio probe, 0/28 cold Stange F_p net probe.
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/EllipticDivisibilityNetsWardWall.lean.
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
    lab_dir = Path(os.environ.get("OTTO_LAB_DIR", Path(__file__).resolve().parent))
    study_dir = lab_dir.parent
    repo_root = study_dir.parent.parent

    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-elliptic-divisibility-nets-ward"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "EllipticDivisibilityNetsWardWall.lean"

    if not res_path.exists() or not lean_path.exists():
        print(json.dumps({"status": "reject", "detail": "missing results.json or Lean file"}))
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results sha256 mismatch: {res_sha}"}))
        return
    if art.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": f"lean sha256 mismatch: {lean_sha}"}))
        return

    data = json.loads(res_path.read_text())
    p1 = data["panel1"]
    p2a = data["panel2a"]
    p2b = data["panel2b"]
    p3 = data["panel3"]
    p4 = data["panel4"]

    checks = [
        (p1["total_curves"] == 24 and p1["ward_checks_passed"] == 480, "panel1 ward != 480/480"),
        (p1["coord_checks_passed"] == 240 and p1["shipsey_parity_passed"] == 24, "panel1 coord/shipsey failed"),
        (p1["rank_w_n_zero_passed"] == 24 and p1["shipsey_ols_slope"] < 0.15, "panel1 rank/OLS failed"),
        (p2a["miller_matches"] == 16 and p2a["bilinearity_matches"] == 16, "panel2a Miller/bilin != 16/16"),
        (p2a["verified_solves"] == 16 and p2a["stange_t2_ic_ols_slope"] < 0.35, "panel2a sub-rho failed"),
        (p2b["ward_z_passed"] == 65 and p2b["gauge_2pow_passed"] == 25, "panel2b 37a1 Z-Ward/gauge failed"),
        (p2b["fit_r2_full"] > 0.995 and p2b["o1_index_recoveries"] == 23, "panel2b 37a1 R^2/O(1) rec failed"),
        (p3["panel3a_exact_rank_n"] == 16 and p3["panel3a_small_subperiods"] == 0, "panel3a rank!=N"),
        (p3["panel3a_quasi_period_exact"] == 16 and p3["panel3a_bm_min_ratio_n"] >= 0.5, "panel3a QP/BM failed"),
        (0.95 <= p3["panel3a_bm_ols_slope"] <= 1.05 and p3["panel3a_bm_r2"] > 0.999, "panel3a BM OLS/R^2 failed"),
        (p3["gauge_ward_passed"] == 280 and p3["gauge_ratio_passed"] == 280 and p3["gauge_neg1_invariant_passed"] == 280, "panel3b gauge failed"),
        (p3["fp_net_formula_matches"] == 28000 and p3["fp_reduced_pairing_trivial_count"] == 28000, "panel3c F_p net degeneracy failed"),
        (p3["max_abs_z_auc"] < 2.5 and p3["max_mi_bc_bits"] <= 0.0002, "panel3c leakage gate failed"),
        (p4["cold_rho_verified"] == 112 and 0.42 <= p4["cold_rho_ols_slope"] <= 0.58, "panel4 rho gate failed"),
        (p4["cold_eds_ratio_probe_solves"] == 0 and p4["cold_stange_fp_net_probe_solves"] == 0, "panel4 cold probes != 0/28"),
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
                    f"Wave 92B verified: P1 24/24 Ward/Shipsey (480/480, 240/240, OLS={p1['shipsey_ols_slope']:.4f}), "
                    f"P2A 16/16 k=2 Stange=Miller & T_2 IC (OLS={p2a['stange_t2_ic_ols_slope']:.4f}), "
                    f"P2B 37a1 Z-height (R^2={p2b['fit_r2_full']:.6f}, 23/23 O(1) rec), "
                    f"P3A 16/16 rank=N & BM L=N (OLS={p3['panel3a_bm_ols_slope']:.4f}), "
                    f"P3BC 28000/28000 F_p Stange trivial (max|Z|={p3['max_abs_z_auc']:.3f}, max MI={p3['max_mi_bc_bits']:.6f}b), "
                    f"P4 112/112 rho (OLS={p4['cold_rho_ols_slope']:.4f}) & 0/28 cold probes, "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
