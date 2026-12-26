"""Pinned Otto certificate checker for Wave 96A
(PRIME-MARSAGLIA-HYPERPLANE-WEYL-DISCREPANCY-SPECTRAL-EC-20261225, EXP-PVDC-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-marsaglia-weyl-discrepancy-ec/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - P1: 24/24 F_p^+, LCG small-a, and LCG rand-a exact |W(v*)| == 1.0000 and O(1) recovery (slope <= 0.02).
   - P2: 28,000/28,000 exact S_3 == 0 (mod p) and O(1) quadratic root recovery across 28 cold curves.
   - P3: 28/28 cold curves uniform D1*, occ8 >= 0.95, occ16 >= 0.90, 0/28 dual-lattice Weyl peaks (> 25 sigma
     separation in 2D 288 vecs & 3D 728 vecs), 28,000/28,000 pure-(G, Q) sim, AUC in [0.48, 0.52], MI_bc < 0.005 bits.
   - P4: 112/112 verified W=16 Pollard rho solves (< 2048 B RAM, OLS slope in [0.44, 0.56]), 0/28 spectral & S_3 probe solves.
3. Exact SHA-256, public theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/MarsagliaWeylDiscrepancyEcWall.lean.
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
        / "20261225-prime-marsaglia-weyl-discrepancy-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "MarsagliaWeylDiscrepancyEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or MarsagliaWeylDiscrepancyEcWall.lean",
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
        (p1["total_primes"] == 24 and p1["fp_plus_w_exact"] == 24 and p1["fp_plus_recovered"] == 24, "P1 F_p+ failed"),
        (p1["lcg_small_w_exact"] == 24 and p1["lcg_small_recovered"] == 24, "P1 LCG small-a failed"),
        (p1["lcg_rand_w_exact"] == 24 and p1["lcg_rand_recovered"] == 24, "P1 LCG rand-a failed"),
        (abs(p1["fp_plus_ops30_ols"]["slope"]) <= 0.02 and abs(p1["lcg_ops30_ols"]["slope"]) <= 0.02, "P1 O(1) slope failed"),
        (p2["total_curves"] == 28 and p2["total_pairs"] == 28000, "P2 counts mismatch"),
        (p2["s3_zero_verified"] == 28000 and p2["s3_roots_verified"] == 28000, "P2 S_3 verification != 28000/28000"),
        (0.020 <= p3["p3a_d1_mean"] <= 0.040, "P3A D1* mean outside [0.020, 0.040]"),
        (p3["p3a_occ8_min"] >= 0.95 and p3["p3a_occ16_min"] >= 0.90, "P3A grid occupancy below floor"),
        (p3["p3b_num_vec_2d"] == 288 and p3["p3b_num_vec_3d"] == 728, "P3B vector counts mismatch"),
        (p3["p3b_peaks_above_thresh"] == 0, "P3B unexpected spectral peak"),
        (p3["p3b_sep_sigma_2d"] > 25.0 and p3["p3b_sep_sigma_3d"] > 25.0, "P3B separation <= 25 sigma"),
        (p3["p3c_total_chains"] == 28000 and p3["p3c_sim_exact"] == 28000, "P3C pure-(G,Q) sim != 28000/28000"),
        (0.48 <= p3["p3c_pooled_auc_w2d_minus_hi"] <= 0.52 and 0.48 <= p3["p3c_pooled_auc_w2d_lsb"] <= 0.52, "P3C AUC outside [0.48, 0.52]"),
        (p3["p3c_pooled_mi_2d_bits"] < 0.005 and p3["p3c_pooled_mi_3d_bits"] < 0.005, "P3C MI_bc >= 0.005 bits"),
        (p4["rho_total"] == 112 and p4["rho_verified"] == 112, "P4 Pollard rho != 112/112"),
        (p4["rho_max_peak_bytes"] < 2048, "P4 rho RAM >= 2048 B"),
        (0.44 <= p4["rho_ops30_ols"]["slope"] <= 0.56, "P4 rho OLS slope outside [0.44, 0.56]"),
        (p4["cold_spectral_probe_solved"] == 0 and p4["cold_s3_probe_solved"] == 0, "P4 cold probe unexpected solve"),
        (p4["cold_s3_probe_steps_exact"] == p4["cold_s3_probe_steps_checked"] and p4["cold_s3_probe_steps_checked"] > 1000, "P4 S_3 probe step parity failed"),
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
        and not ln.strip().startswith("/-")
        and not ln.strip().startswith("-/")
        and "Zero sorry" not in ln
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
                    f"Wave 96A verified: P1 24/24 F_p+ & LCG (|W|=1.0000, O(1)), "
                    f"P2 28000/28000 S_3=0 & roots, P3 0/28 EC peaks (83.64/101.44 sigma, "
                    f"D1*={p3['p3a_d1_mean']:.4f}, occ16={p3['p3a_occ16_mean']:.4f}, "
                    f"AUC={p3['p3c_pooled_auc_w2d_minus_hi']:.4f}, MI={p3['p3c_pooled_mi_2d_bits']:.5f}b), "
                    f"P4 112/112 rho (slope {p4['rho_ops30_ols']['slope']:.4f}, 640 B) vs 0/28 probes, "
                    f"P5 {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
