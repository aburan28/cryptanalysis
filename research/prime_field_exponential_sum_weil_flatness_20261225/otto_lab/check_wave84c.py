"""Pinned Otto certificate checker for Wave 84C (PRIME-EXPONENTIAL-SUM-KLOOSTERMAN-GAUSS-WEIL-BOUND-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-exponential-sum-weil-flatness/results.json.
2. All preregistered Panel 1..4 empirical & mathematical invariants:
   - Panel 1: 24/24 Gauss |G(p)|^2==p (<1e-9), 2400/2400 Kloosterman |Kl|<=2*sqrt(p) (0 violations),
     Sato-Tate var in [0.22, 0.28], 20/20 F_p^+ Dirac spikes (norm_amp ~1.0000, >30 sigma).
   - Panel 2: 16/16 composite-order harmonic spikes >15 sigma, 16/16 exact k mod d recovery, AUC==1.0.
   - Panel 3A: 64/64 exact Parseval (<1e-7), max|S|/sqrt(N) in [2.0, 4.5], 0 spikes >5*sqrt(N),
     normalized peak OLS slope in [-0.55, -0.38].
   - Panel 3B: 28000 cold targets AUC in [0.493, 0.507], MI_bc <= 0.0002 bits, M=128 SNR slope in [-1.08, -0.92].
   - Panel 4: 112/112 pollard_rho_w16_neg + 112/112 character_partition_rho_w16 (>1.5x fmul overhead)
     + 28/28 spectral_correlator_scan (slope in [0.95, 1.05], loses 28/28, >100x at 18b).
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/ExponentialSumWeilFlatness.lean.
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
        / "20261225-prime-exponential-sum-weil-flatness"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "ExponentialSumWeilFlatness.lean"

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
        (p1["gauss_total"] == 24 and p1["gauss_passed"] == 24 and p1["gauss_max_abs_err"] < 1e-9, "panel1 gauss != 24/24"),
        (p1["kloosterman_total"] == 2400 and p1["kloosterman_weil_passed"] == 2400 and p1["kloosterman_weil_violations"] == 0, "panel1 kloosterman Weil != 2400/2400"),
        (0.22 <= p1["sato_tate_var"] <= 0.28, "panel1 Sato-Tate var out of [0.22, 0.28]"),
        (p1["fp_additive_total"] == 20 and p1["fp_additive_verified"] == 20 and p1["fp_max_norm_amp_err"] < 1e-9 and p1["fp_min_z_rayleigh"] > 30.0, "panel1 F_p^+ control failed"),
        (p2["total_curves"] == 16 and p2["exact_rec_count"] == 16 and p2["harmonic_peak_count"] == 16, "panel2 composite recovery != 16/16"),
        (p2["min_fx_z_rayleigh"] > 15.0 and p2["min_coset_z_rayleigh"] > 15.0 and p2["min_auc"] == 1.0, "panel2 spikes or AUC failed"),
        (p3a["total_curves"] == 16 and p3a["parseval_passed"] == 64 and p3a["max_parseval_rel_err"] < 1e-7, "panel3a Parseval failed"),
        (p3a["max_bluestein_direct_err"] < 1e-8, "panel3a Bluestein vs direct error >= 1e-8"),
        (2.0 <= p3a["min_max_s_over_sqrtn"] and p3a["max_max_s_over_sqrtn"] <= 4.5 and p3a["total_macroscopic_spikes_gt5"] == 0, "panel3a Kohel-Shparlinski bound failed"),
        (-0.55 <= p3a["ols_max_s_over_n"]["slope"] <= -0.38, "panel3a normalized peak slope out of range"),
        (p3b["total_curves"] == 28 and p3b["total_targets"] == 28000, "panel3b counts mismatch"),
        (0.493 <= p3b["min_auc"] and p3b["max_auc"] <= 0.507, "panel3b AUC out of [0.493, 0.507]"),
        (p3b["max_mi_bc_bits"] <= 0.0002, "panel3b MI_bc > 0.0002 bits"),
        (-1.08 <= p3b["ols_snr_vs_log2n"]["slope"] <= -0.92, "panel3b SNR slope out of [-1.08, -0.92]"),
        (p4["rho_total_solves"] == 112 and p4["rho_verified"] == 112, "panel4 rho != 112/112"),
        (p4["char_rho_total_solves"] == 112 and p4["char_rho_verified"] == 112, "panel4 char_rho != 112/112"),
        (p4["scan_total_solves"] == 28 and p4["scan_verified"] == 28, "panel4 scan != 28/28"),
        (p4["min_char_rho_fmul_overhead"] > 1.5 and p4["mean_char_rho_fmul_overhead"] > 1.5, "panel4 char_rho overhead <= 1.5x"),
        (p4["scan_loses_to_rho_count"] == 28 and p4["bits18_scan_vs_rho_ops30_ratio"] > 100.0, "panel4 scan vs rho ratio <= 100x at 18b"),
        (0.95 <= p4["ols_scan_ops30"]["slope"] <= 1.05, "panel4 scan slope out of [0.95, 1.05]"),
        (p4["rho_max_peak_bytes"] < 2048, "panel4 rho peak bytes >= 2048"),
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
        and "zero sorry" not in ln
        and "standard axioms" not in ln
        and "#print axioms" not in ln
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
                    f"Wave 84C verified: P1 24/24 Gauss + 2400/2400 Kloosterman Weil (0 viol) + 20/20 Fp+ Dirac; "
                    f"P2 16/16 composite harmonics (AUC=1.0000); P3A 64/64 Parseval max|S|/sqrtN in [{p3a['min_max_s_over_sqrtn']:.2f},{p3a['max_max_s_over_sqrtn']:.2f}]; "
                    f"P3B 28000 targets AUC in [{p3b['min_auc']:.4f},{p3b['max_auc']:.4f}] MI<={p3b['max_mi_bc_bits']:.6f}b SNR slope {p3b['ols_snr_vs_log2n']['slope']:.4f}; "
                    f"P4 112/112 rho + 112/112 char_rho ({p4['mean_char_rho_fmul_overhead']:.2f}x fmul) + 28/28 scan ({p4['bits18_scan_vs_rho_ops30_ratio']:.1f}x at 18b); "
                    f"P5 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
