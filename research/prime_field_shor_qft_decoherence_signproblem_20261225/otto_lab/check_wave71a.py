"""Pinned Otto certificate checker for Wave 71A (PRIME-SHOR-QFT-DECOHERENCE-SIGNPROBLEM-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-shor-qft-decoherence-signproblem/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 12/12 exact QFT_N (dual-line mass >= 0.999999, max off-ridge < 1e-20) and
     12/12 radix-2 QFT_{2^m} (rounded ridge >= 4/pi^2, near-ridge >= 0.80) verified [k_rec]G==Q.
   - Panel 2: global depolarizing max visibility error < 1e-10, gamma=1 MI < 1e-10 & TVD < 1e-10,
     per-qubit p_z=0.50 residual visibility < 1e-10, exact L^1/L^2 slopes (0.500 1D, 1.000 2D),
     single-bin MC slope in [0.85, 1.15], birthday U-statistic MC slope in [0.42, 0.58].
   - Panel 3: 23/26 live statevector Grover curves, max Grover analytic error < 1e-9,
     304/304 verified W=16 Pollard rho solves, ladder slopes Shor in [-0.05, 0.02],
     Grover in [0.48, 0.52], Pollard rho in [0.46, 0.54], flat Rho/Grover ratio slope in [-0.05, 0.05].
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/ShorQftDecoherenceSignProblem.lean.
"""
import hashlib
import json
import math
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
        / "20261225-prime-shor-qft-decoherence-signproblem"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "ShorQftDecoherenceSignProblem.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or ShorQftDecoherenceSignProblem.lean",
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
        (p1["total_curves"] == 12 and p1["qft_n_verified"] == 12 and p1["qft_2m_verified"] == 12, "panel1 recovery != 12/12"),
        (p1["min_qft_n_dual_line_mass"] >= 0.999999, "panel1 QFT_N dual-line mass < 0.999999"),
        (p1["max_qft_n_off_ridge_prob"] < 1e-20, "panel1 QFT_N off-ridge >= 1e-20"),
        (p1["min_qft_2m_exact_rounded_ridge_mass"] >= 4.0 / (math.pi * math.pi), "panel1 QFT_2m exact ridge < 4/pi^2"),
        (p1["min_qft_2m_near_ridge_pm1_mass"] >= 0.80, "panel1 QFT_2m near-ridge < 0.80"),
        (p2["max_depol_visibility_err"] < 1e-10, "panel2 depol visibility err >= 1e-10"),
        (p2["max_gamma1_mutual_info_bits"] < 1e-10, "panel2 gamma=1 MI >= 1e-10"),
        (p2["max_gamma1_tvd_to_uniform"] < 1e-10, "panel2 gamma=1 TVD >= 1e-10"),
        (p2["max_pz05_coset_visibility"] < 1e-10, "panel2 p_z=0.50 visibility >= 1e-10"),
        (abs(p2["ols_qft_1d_l1_over_l2"]["slope"] - 0.5) < 1e-6, "panel2 1D L1/L2 slope != 0.5"),
        (abs(p2["ols_qft_2d_l1_over_l2"]["slope"] - 1.0) < 1e-6, "panel2 2D L1/L2 slope != 1.0"),
        (0.85 <= p2["ols_single_bin_mc_mean"]["slope"] <= 1.15, "panel2 single-bin MC slope outside [0.85, 1.15]"),
        (0.42 <= p2["ols_birthday_mc_mean"]["slope"] <= 0.58, "panel2 birthday MC slope outside [0.42, 0.58]"),
        (p3["total_curves"] == 26 and p3["live_statevector_grover_curves"] == 23, "panel3 curve counts mismatch"),
        (p3["max_grover_analytic_err"] < 1e-9, "panel3 Grover error >= 1e-9"),
        (p3["total_rho_targets"] == 304 and p3["total_rho_verified"] == 304, "panel3 rho solves != 304/304"),
        (-0.05 <= p3["ladder_ols_shor"]["slope"] <= 0.02, "panel3 Shor slope outside [-0.05, 0.02]"),
        (0.48 <= p3["ladder_ols_grover"]["slope"] <= 0.52, "panel3 Grover slope outside [0.48, 0.52]"),
        (0.46 <= p3["ladder_ols_rho"]["slope"] <= 0.54, "panel3 Rho slope outside [0.46, 0.54]"),
        (-0.05 <= p3["ladder_ols_rho_over_grover"]["slope"] <= 0.05, "panel3 Rho/Grover slope outside [-0.05, 0.05]"),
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
        and "Zero `sorry`" not in ln
        and "0 sorry" not in ln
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
                    f"Wave 71A verified: P1 12/12 QFT_N (1.000000 mass) + 12/12 QFT_2m (>={p1['min_qft_2m_near_ridge_pm1_mass']:.4f} near); "
                    f"P2 depol err {p2['max_depol_visibility_err']:.2e}, gamma=1 MI 0.0, L1 slope 0.5000, "
                    f"MC single {p2['ols_single_bin_mc_mean']['slope']:.4f} / bday {p2['ols_birthday_mc_mean']['slope']:.4f}; "
                    f"P3 Shor {p3['ladder_ols_shor']['slope']:.4f} vs Grover {p3['ladder_ols_grover']['slope']:.4f} vs "
                    f"Rho {p3['ladder_ols_rho']['slope']:.4f} (304/304 verified); {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
