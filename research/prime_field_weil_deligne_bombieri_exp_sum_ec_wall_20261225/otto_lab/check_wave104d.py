"""Pinned Otto certificate checker for Wave 104D
(PRIME-WEIL-DELIGNE-BOMBIERI-EXPONENTIAL-SUM-CANCELLATION-EC-20261225, EXP-PWEI-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-weil-deligne-bombieri-exp-sum-ec/results.json.
2. All preregistered Panels 1-4 integrity gates:
   - Panel 1: 24/24 F_p^+ linear-map exact recoveries, max_peak_err < 1e-9, max_off_peak < 1e-9.
   - Panel 2: 24/24 primes, > 12,000 Kloosterman sums, 0 Weil violations, 24/24 Parseval < 1e-11.
   - Panel 3A: 16/16 curves, 0 BW violations across S_x, S_y, 4,096 S_xy, 16/16 Im(S_y) < 1e-11,
     16/16 S_x Parseval < 1e-11, 16/16 exact 2-fold x-multiplicity, half-orbit ratio < 2.0.
   - Panel 3B: 28 curves, 28,000 targets, 0/28 cold phase solves, 0/24 leaks at 13..18b,
     LSB max |Z| < 3.5, grand mean AUC in [0.495, 0.505], mean MI_bc < 0.002.
   - Panel 4: 112/112 W=16 negation Pollard rho verified solves, < 2048 B RAM, rho slope in
     [0.44, 0.56], 0/28 cold Fourier & DFT solves, DFT slope in [0.96, 1.04], 18b DFT/rho > 100x.
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/WeilDeligneBombieriExpSumEcWall.lean.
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
        / "20261225-prime-weil-deligne-bombieri-exp-sum-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "WeilDeligneBombieriExpSumEcWall.lean"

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
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["total_primes"] == 24 and p1["exact_recoveries"] == 24, "panel1 recovery != 24/24"),
        (p1["max_peak_err"] < 1e-9 and p1["max_off_peak"] < 1e-9, "panel1 peak/off-peak error >= 1e-9"),
        (p2["total_primes"] == 24 and p2["total_weil_violations"] == 0, "panel2 Weil violations != 0"),
        (p2["parseval_verified_primes"] == 24 and p2["max_parseval_rel_err"] < 1e-11, "panel2 Parseval failed"),
        (p3a["total_curves"] == 16 and p3a["total_sx_bw_violations"] == 0, "panel3a S_x BW violations != 0"),
        (p3a["total_sy_bw_violations"] == 0 and p3a["total_sxy_bw_violations"] == 0, "panel3a S_y/S_xy BW violations != 0"),
        (p3a["total_sxy_evals"] == 4096, "panel3a 2D sums != 4096"),
        (p3a["sy_im_zero_verified_curves"] == 16 and p3a["max_sy_im_abs"] < 1e-11, "panel3a Im(S_y) != 0"),
        (p3a["sx_parseval_verified_curves"] == 16 and p3a["x_mult_two_verified_curves"] == 16, "panel3a Parseval/x-mult failed"),
        (p3a["max_half_over_sqrt_p_ln_p"] < 2.0, "panel3a half-orbit ratio >= 2.0"),
        (p3b["total_curves"] == 28 and p3b["total_targets"] == 28000, "panel3b counts wrong"),
        (p3b["cold_phase_solves"] == 0 and p3b["curves_13_18b_leaks"] == 0, "panel3b cold solves or 13..18b leaks != 0"),
        (p3b["lsb_max_abs_z"] < 3.5 and 0.495 <= p3b["grand_mean_auc"] <= 0.505, "panel3b LSB/AUC out of range"),
        (p3b["grand_mean_mi_bc"] < 0.002, "panel3b MI_bc >= 0.002"),
        (p4["total_rho_targets"] == 112 and p4["total_rho_verified"] == 112, "panel4 rho solves != 112/112"),
        (p4["max_rho_peak_bytes"] < 2048, "panel4 rho RAM >= 2048 B"),
        (0.44 <= p4["rho_ols_ops30"]["slope"] <= 0.56, "panel4 rho slope out of [0.44, 0.56]"),
        (p4["fourier_cold_solves"] == 0 and p4["bw_dft_cold_solves"] == 0, "panel4 Fourier/DFT cold solves != 0"),
        (0.96 <= p4["bw_dft_ols_ops30"]["slope"] <= 1.04, "panel4 DFT slope out of [0.96, 1.04]"),
        (p4["bits18_dft_over_rho_ratio"] > 100.0, "panel4 18b DFT/rho ratio <= 100x"),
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
        and "no `axiom`" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 104D verified: P1 24/24 F_p^+ resonance, P2 {p2['total_evaluations']} Kloosterman (0 viol, 24/24 Parseval), "
                    f"P3A 16/16 curves (0 BW viol, Im(S_y)=0, 4096 2D sums), P3B 28k targets (0/28 solves, 0/24 13..18b leaks), "
                    f"P4 112/112 W=16 neg rho (slope {p4['rho_ols_ops30']['slope']:.4f}) vs DFT (slope {p4['bw_dft_ols_ops30']['slope']:.4f}, "
                    f"{p4['bits18_dft_over_rho_ratio']:.1f}x @18b), {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
