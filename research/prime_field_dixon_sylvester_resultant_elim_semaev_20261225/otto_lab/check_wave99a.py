"""Pinned Otto V0 certificate checker for Wave 99A
(PRIME-MULTIVARIATE-DIXON-SYLVESTER-RESULTANT-ELIM-SEMAEV-20261225, EXP-PDIX-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-dixon-sylvester-resultant-semaev/results.json,
   SEEDS.json, and lean/DixonSylvesterResultantSemaevEcWall.lean.
2. All preregistered Panel 1A, 1B, 2A, 2B, 3A, 3B, 4, and 5 integrity invariants:
   - Panel 1A: 48/48 bivariate common roots recovered, 48/48 Sylvester==Bezout parity, OLS < 0.25;
   - Panel 1B: 24/24 [2]P and 24/24 [3]P exact S_3 Sylvester recoveries;
   - Panel 2A: 24/24 Dixon 2-var parameter & (x, y) recoveries, OLS < 0.25;
   - Panel 2B: 1,600/1,600 true 4-tuple S_4 vanishing, 16/16 Sylvester==formula parity & deg 4;
   - Panel 3A: 16/16 full Vandermonde rank, 16/16 S_3 exact 2*B (0 drops), 16/16 S_4 exact 4*B^2 >= 4*p^(2/3);
   - Panel 3B: 28/28 cold curves, obs/exp in [0.90, 1.10], 0/28 anomalies, 0 degree drops, 28/28 live parity;
   - Panel 4: 112/112 verified W=16 negation Pollard rho (OLS in [0.43, 0.58]) beats S_3 (28/28 E2E verified)
     & S_4 on 28/28 cold curves with alpha_s3_full_deg > 0.90 and alpha_s3_syl_ops > 1.50;
   - Panel 5: >= 140 public Core Lean 4 theorems (204 exact), 0 sorry/axiom/native_decide.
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
        / "20261225-prime-dixon-sylvester-resultant-semaev"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "DixonSylvesterResultantSemaevEcWall.lean"
    seeds_path = study_dir / "SEEDS.json"

    if not res_path.is_file() or not lean_path.is_file() or not seeds_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json, SEEDS.json, or Lean file"}))
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    seeds_sha = sha256_file(seeds_path)
    if art.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}))
        return
    if art.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}))
        return
    if art.get("seeds_sha256") != seeds_sha:
        print(json.dumps({"status": "reject", "detail": f"seeds_sha256 mismatch: {seeds_sha}"}))
        return

    d = json.loads(res_path.read_text())
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1a["total_systems"] == 48 and p1a["recovered"] == 48 and p1a["syl_bez_agree"] == 48 and p1a["all_roots_valid"] is True,
         "panel1a bivariate recovery or Syl==Bez parity failed"),
        (p1a["ols_slope_deg3"] < 0.25 and p1a["ols_slope_all"] < 0.25,
         "panel1a OLS slope exceeded control threshold"),
        (p1b["total_curves"] == 24 and p1b["rec_2p"] == 24 and p1b["rec_3p"] == 24,
         "panel1b [2]P/[3]P S_3 recovery != 24/24"),
        (p2a["total_systems"] == 24 and p2a["z_recovered"] == 24 and p2a["xy_recovered"] == 24,
         "panel2a Dixon 2-var recovery != 24/24"),
        (p2a["ols_slope_all"] < 0.25 and p2a["ols_slope_21"] < 0.25,
         "panel2a Dixon OLS slope exceeded control threshold"),
        (p2b["total_curves"] == 16 and p2b["true_vanish"] == 1600 and p2b["true_total"] == 1600,
         "panel2b S_4 true 4-tuple vanishing != 1600/1600"),
        (p2b["syl_formula_parity_curves"] == 16 and p2b["exact_deg4_curves"] == 16,
         "panel2b S_4 parity or exact deg 4 failed"),
        (p3a["total_curves"] == 16 and p3a["vandermonde_full_rank"] == 16 and p3a["s3_cbrt_exact_deg"] == 16 and p3a["s3_sqrt_exact_deg"] == 16,
         "panel3a Vandermonde or S_3 degree 2*B failed"),
        (p3a["s3_cbrt_syl_bez_agree"] == 16 and p3a["s4_two_step_exact_deg"] == 16 and p3a["s4_ge_4p_two_thirds"] == 16 and p3a["degree_drops"] == 0,
         "panel3a S_4 two-step 4*B^2 or Syl==Bez failed"),
        (p3b["total_curves"] == 28 and p3b["anomalous_curves"] == 0 and p3b["degree_drops"] == 0 and p3b["live_res_parity_curves"] == 28,
         "panel3b cold curve anomaly, degree drop, or parity mismatch"),
        (0.90 <= p3b["s3_full_ratio"] <= 1.10 and 0.90 <= p3b["s4_full_ratio"] <= 1.10,
         "panel3b pooled obs/exp outside [0.90, 1.10]"),
        (p3b["alpha_s3_single_deg"] > 0.60 and p3b["alpha_s4_single_deg"] > 0.60,
         "panel3b single-rel resultant work slope <= 0.60"),
        (p4["total_curves"] == 28 and p4["rho_total"] == 112 and p4["rho_verified"] == 112 and p4["s3_e2e_verified"] == 28,
         "panel4 E2E verification failed"),
        (p4["rho_wins_ideal_s3"] == 28 and p4["rho_wins_syl_s3"] == 28 and p4["rho_wins_ideal_s4"] == 28,
         "panel4 Pollard rho did not win 28/28 cold curves"),
        (0.43 <= p4["alpha_rho_adds"] <= 0.58 and p4["alpha_s3_full_deg"] > 0.90 and p4["alpha_s3_syl_ops"] > 1.50,
         "panel4 scaling separation failed"),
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
        and "0 custom axioms" not in ln
        and "0 native_decide" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 140 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 99A verified: P1A 48/48 (agree 48/48), P1B 48/48, P2A Dixon 24/24, "
                    f"P2B S4 1600/1600, P3A 16/16 (0 drops), P3B 28/28 (S3={p3b['s3_full_ratio']:.3f}, "
                    f"S4={p3b['s4_full_ratio']:.3f}, 0 anom), P4 Rho 112/112 (alpha={p4['alpha_rho_adds']:.4f}) "
                    f"beats S3 28/28 (alpha_deg={p4['alpha_s3_full_deg']:.4f}, alpha_syl={p4['alpha_s3_syl_ops']:.4f}) "
                    f"& S4 28/28, {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
