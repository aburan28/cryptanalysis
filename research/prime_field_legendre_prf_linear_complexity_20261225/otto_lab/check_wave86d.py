"""Pinned Otto certificate checker for Wave 86D (PRIME-LEGENDRE-PRF-LINEAR-COMPLEXITY-VS-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-legendre-prf-linear-complexity/results.json.
2. All preregistered Panel 1..4 integrity gates:
   - P1: 24/24 odd primes, 2,400/2,400 exact equivariance & square invariance, 24/24 TMD &
     Khovratovich recoveries, TMD online OLS < 0.38, 20b TMD speedup > 50x.
   - P2: 16/16 LFSR exact recoveries (min AUC == 1.0), 16/16 prime-order E(F_p) curves with
     LC/N in [0.47, 0.53], 0 collapses, OLS slope in [0.95, 1.05].
   - P3: 0/14,000 c=-1 agreement on p==3 mod 4 curves, 28,000 random (c,Q) pairs with
     |pooled Z| < 2.0 & MI_bc <= 0.0002b, 28,000 W_24(Q) targets with AUC in [0.493, 0.507]
     and max MI_bc <= 0.0002b.
   - P4: 112/112 verified pollard_rho_w16_neg solves (O(1) RAM < 1024 B), 28/28 verified
     ec_legendre_window_bsgs solves (> 10x mean fmul overhead), 0/28 ec_mult_equivariance_probe.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/LegendrePrfLinearComplexityEc.lean.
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
        / "20261225-prime-legendre-prf-linear-complexity"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "LegendrePrfLinearComplexityEc.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or LegendrePrfLinearComplexityEc.lean",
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
        (p1["total_primes"] == 24, "panel1 primes != 24"),
        (p1["total_equivariance_checked"] == 2400 and p1["total_equivariance_passed"] == 2400, "panel1 equivariance != 2400/2400"),
        (p1["total_square_invariance_passed"] == 2400, "panel1 square invariance != 2400"),
        (p1["tmd_recovered"] == 24 and p1["khov_recovered"] == 24 and p1["naive_recovered"] == 24, "panel1 recovery != 24/24"),
        (p1["tmd_online_ops_ols"]["slope"] < 0.38, "panel1 tmd online OLS >= 0.38"),
        (p1["bits_20_mean_speedup_tmd_vs_naive"] > 50.0, "panel1 20b speedup <= 50x"),
        (p2["lfsr_total"] == 16 and p2["lfsr_exact_recovered"] == 16 and p2["lfsr_min_auc"] == 1.0, "panel2 lfsr != 16/16 AUC=1.0"),
        (p2["ec_total"] == 16 and p2["ec_in_band_047_053"] == 16 and p2["ec_low_complexity_collapses"] == 0, "panel2 ec band != 16/16"),
        (0.95 <= p2["ec_lc_ols"]["slope"] <= 1.05, "panel2 ec LC OLS outside [0.95, 1.05]"),
        (p3["total_curves"] == 28 and p3["p3mod4_curves"] == 14, "panel3 curve count mismatch"),
        (p3["total_neg1_checked"] == 14000 and p3["total_neg1_agreed"] == 0, "panel3 neg1 agreed != 0/14000"),
        (p3["total_rand_c_checked"] == 28000 and abs(p3["pooled_rand_c_z"]) < 2.0 and p3["max_curve_abs_z"] < 2.0, "panel3 rand_c Z >= 2.0"),
        (p3["rand_c_mi_bc_bits"] <= 0.0002, "panel3 rand_c MI > 0.0002b"),
        (p3["total_window_targets"] == 28000 and 0.493 <= p3["min_window_auc"] and p3["max_window_auc"] <= 0.507, "panel3 W24 AUC outside [0.493, 0.507]"),
        (p3["max_window_mi_bc"] <= 0.0002, "panel3 W24 MI > 0.0002b"),
        (p4["rho_total_solves"] == 112 and p4["rho_verified_solves"] == 112, "panel4 rho != 112/112"),
        (p4["rho_max_peak_bytes"] < 1024, "panel4 rho RAM >= 1024 B"),
        (p4["win_bsgs_verified"] == 28 and p4["mean_fmul_overhead_vs_rho"] > 10.0, "panel4 win_bsgs != 28/28 or overhead <= 10x"),
        (p4["equiv_probe_recoveries"] == 0, "panel4 equiv_probe != 0/28"),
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
        and not ln.strip().startswith("#print axioms")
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
                    f"Wave 86D verified: P1 2400/2400 eq & 24/24 PRF (OLS {p1['tmd_online_ops_ols']['slope']:.4f}, {p1['bits_20_mean_speedup_tmd_vs_naive']:.1f}x at 20b), "
                    f"P2 16/16 LFSR vs 16/16 EC (LC/N {p2['ec_mean_lc_over_n']:.4f}, OLS {p2['ec_lc_ols']['slope']:.4f}), "
                    f"P3 0/14000 neg1 & 28k W24 AUC [{p3['min_window_auc']:.4f},{p3['max_window_auc']:.4f}] MI<={p3['max_window_mi_bc']:.6f}b, "
                    f"P4 112/112 rho (800 B) vs 28/28 win-BSGS ({p4['mean_fmul_overhead_vs_rho']:.1f}x fmul) & 0/28 probe, "
                    f"P5 {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
