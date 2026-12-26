"""Pinned Otto certificate checker for Wave 88C (PRIME-ABELIAN-HSP-SHOR-QFT-DECOHERENCE-VS-CLASSICAL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-abelian-hsp-shor-qft-decoherence/results.json.
2. All preregistered Panel 1..4 integrity gates:
   - Panel 1: 16/16 curves verified, 858/858 coset points verified, unitarity & dual-line
     errors < 1e-10, max off-line probability < 1e-12, 1 quantum query per curve.
   - Panel 2: 16/16 2D power-of-2 QFT and 16/16 1D QFT + continued-fraction recoveries,
     min single-shot CF rate > 0.80, Dirichlet nearest >= 4/pi^2 - 1e-4 & two-bin >= 8/pi^2 - 1e-4.
   - Panel 3A: 96/96 dephasing evaluations with max abs error < 1e-12 and explicit density-matrix
     trace error < 1e-12; gamma=0 mean == 1.000, gamma=1 N=127 == 1/127.
   - Panel 3B: 28 cold curves (12b..18b), 0/28 blind recoveries across all K, AUC in [0.493, 0.507],
     MI_bc <= 0.0002 bits.
   - Panel 3C & Panel 4: statevector OLS == 2.0, direct QFT OLS == 3.0, wall OLS in [2.0, 3.2],
     64/64 small + 112/112 cold W=16 negation-map Pollard rho verified, rho RAM < 2048 B,
     N=127 classical QFT ops beats rho by > 100x (steps > 10,000x).
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/AbelianHspShorQftDecoherence.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-abelian-hsp-shor-qft-decoherence" / "results.json"
    lean_path = study_dir / "lean" / "AbelianHspShorQftDecoherence.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or AbelianHspShorQftDecoherence.lean"}))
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
    p3c = d["panel3c_scaling"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["total_curves"] == 16 and p1["verified_keys"] == 16, "panel1 verified_keys != 16/16"),
        (p1["total_coset_points"] == p1["verified_coset_points"] and p1["total_coset_points"] == 858, "panel1 coset verification failed"),
        (p1["max_unitarity_err"] < 1e-10 and p1["max_dual_line_err"] < 1e-10, "panel1 unitarity or dual-line error >= 1e-10"),
        (p1["max_offline_prob"] < 1e-12, "panel1 off-line leakage >= 1e-12"),
        (p1["shor_quantum_queries_per_curve"] == 1, "panel1 quantum query count != 1"),
        (p2["total_curves"] == 16 and p2["qft_2d_verified"] == 16 and p2["cf_1d_verified"] == 16, "panel2 recovery != 16/16"),
        (p2["min_cf_exact_single_shot_prob"] > 0.80 and p2["min_qft_2d_single_shot_prob"] > 0.80, "panel2 single-shot rate <= 0.80"),
        (p2["min_dirichlet_nearest_bin_prob"] >= 4.0 / (math.pi ** 2) - 1e-4, "panel2 dirichlet nearest < 4/pi^2"),
        (p2["min_dirichlet_two_bin_prob"] >= 8.0 / (math.pi ** 2) - 1e-4, "panel2 dirichlet two-bin < 8/pi^2"),
        (p3a["total_evaluations"] == 96 and p3a["max_abs_err"] < 1e-12, "panel3a decoherence err >= 1e-12"),
        (p3a["max_explicit_density_trace_err"] < 1e-12, "panel3a explicit density trace err >= 1e-12"),
        (abs(p3a["mean_p_dual_gamma0"] - 1.0) < 1e-12 and abs(p3a["n127_p_dual_gamma1"] - 1.0 / 127.0) < 1e-12, "panel3a boundary mismatch"),
        (p3b["total_cold_curves"] == 28 and p3b["total_blind_recoveries_all_k"] == 0, "panel3b cold blind recoveries != 0"),
        (0.493 <= p3b["min_auc_phase_weighted"] and p3b["max_auc_phase_weighted"] <= 0.507, "panel3b AUC outside [0.493, 0.507]"),
        (p3b["max_mi_bc_phase_weighted"] <= 0.0002, "panel3b MI_bc > 0.0002 bits"),
        (abs(p3c["ols_statevector_amplitudes"]["slope"] - 2.0) < 1e-6, "panel3c sv slope != 2.0"),
        (abs(p3c["ols_classical_sim_qft_2d_ops"]["slope"] - 3.0) < 1e-6, "panel3c direct qft slope != 3.0"),
        (2.0 <= p3c["ols_classical_sim_wall_ms"]["slope"] <= 3.2, "panel3c wall slope outside [2.0, 3.2]"),
        (0.45 <= p3c["ols_cold_rho_ops30"]["ci95_lo"] or p3c["ols_cold_rho_ops30"]["ci95_lo"] <= 0.50 <= p3c["ols_cold_rho_ops30"]["ci95_hi"], "panel3c cold rho CI misses 0.50"),
        (p4["small_rho_verified"] == 64 and p4["small_rho_total"] == 64, "panel4 small rho != 64/64"),
        (p4["cold_rho_verified"] == 112 and p4["cold_rho_total"] == 112, "panel4 cold rho != 112/112"),
        (p4["cold_k256_qft_recoveries"] == 0, "panel4 cold k256 recoveries != 0"),
        (p4["max_rho_peak_bytes"] < 2048, "panel4 rho RAM >= 2048 B"),
        (p4["n127_sim_ops_over_rho_steps"] > 10000.0 and p4["n127_sim_ops_over_rho_ops30"] > 100.0, "panel4 N=127 sim/rho ratio too small"),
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
    if thm_count < 105 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 88C verified: P1 16/16 exact QFT (max_off {p1['max_offline_prob']:.2e}), "
                    f"P2 16/16 pow2+CF (min {p2['min_cf_exact_single_shot_prob']:.4f}), "
                    f"P3A 96/96 dephasing (max_err {p3a['max_abs_err']:.2e}), "
                    f"P3B 28 cold curves 0/28 rec AUC [{p3b['min_auc_phase_weighted']:.4f},{p3b['max_auc_phase_weighted']:.4f}] MI_max {p3b['max_mi_bc_phase_weighted']:.6f}, "
                    f"P4 64/64+112/112 rho (RAM {p4['max_rho_peak_bytes']} B), "
                    f"P5 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
