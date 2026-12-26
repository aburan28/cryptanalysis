"""Pinned Otto certificate checker for Wave 107B
(PRIME-STATISTICAL-QUERY-DIMENSION-PARITY-ML-LEARNABILITY-EC-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-sq-dimension-parity-ml-learnability-ec/results.json.
2. All 5 panels' preregistered invariants:
   - Panel 1: 24/24 structured F_p primes (144/144 learner-tasks) >= 92% acc and >= 0.96 ROC-AUC.
   - Panel 2: 16/16 exact FWHT Walsh-Hadamard orthogonality, 16/16 GF(2) Gaussian elimination
     recovery, and 0/16 learned across MLP, RBF Kernel Ridge, and k=7 k-NN.
   - Panel 3A: 16/16 cold curves exact Parseval conservation (< 1e-10), 0/16 heavy Fourier
     characters, max |pooled Z| < 2.5 vs 64-permutation null.
   - Panel 3B: 28 cold curves (28,000 targets), 0/28 learned on LSB(k) or MSB(k), max |Z| < 3.5,
     28/28 noiseless-oracle halving sanity check vs 0/28 MLP and 0/28 RBF halving solves.
   - Panel 4: 112/112 verified W=16 negation Pollard rho solves, peak_bytes < 1024 B,
     ops30 OLS slope in [0.40, 0.56], SQ sample wall OLS slope >= 0.85, 0/28 ML beats rho.
3. Exact SHA-256, theorem count >= 165, zero sorry/axiom/native_decide in
   lean/StatisticalQueryParityMlLearnabilityEcWall.lean.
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
        / "20261225-prime-sq-dimension-parity-ml-learnability-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "StatisticalQueryParityMlLearnabilityEcWall.lean"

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
        (p1["total_primes"] == 24 and p1["passed_primes"] == 24, "panel1 passed_primes != 24/24"),
        (p1["passed_learner_tasks"] == 144, "panel1 passed_learner_tasks != 144"),
        (p1["min_acc_overall"] >= 0.92, "panel1 min_acc < 0.92"),
        (p1["min_auc_overall"] >= 0.96, "panel1 min_auc < 0.96"),
        (p2["total_parities"] == 16 and p2["fwht_ortho_exact_count"] == 16, "panel2 fwht != 16/16"),
        (p2["gf2_recovered_count"] == 16, "panel2 gf2 != 16/16"),
        (
            p2["mlp_learned_count"] == 0
            and p2["rbf_learned_count"] == 0
            and p2["knn_learned_count"] == 0,
            "panel2 ML learned > 0",
        ),
        (p3a["total_curves"] == 16 and p3a["parseval_exact_count"] == 16, "panel3a parseval != 16/16"),
        (p3a["max_parseval_err"] < 1e-10, "panel3a parseval_err >= 1e-10"),
        (p3a["heavy_char_count"] == 0, "panel3a heavy_char > 0"),
        (p3a["max_abs_pooled_z"] < 2.5, "panel3a max |pooled Z| >= 2.5"),
        (p3b["total_curves"] == 28 and p3b["total_targets"] == 28000, "panel3b counts mismatch"),
        (p3b["learned_curves_any"] == 0, "panel3b learned_curves_any > 0"),
        (p3b["max_abs_z_all"] < 3.5, "panel3b max |Z| >= 3.5"),
        (p3b["oracle_halving_solved"] == 28, "panel3b oracle halving != 28/28"),
        (p3b["mlp_halving_solved"] == 0 and p3b["rbf_halving_solved"] == 0, "panel3b ML halving > 0"),
        (p4["total_rho_solves"] == 112 and p4["verified_rho_solves"] == 112, "panel4 rho != 112/112"),
        (p4["max_rho_peak_bytes"] < 1024, "panel4 rho peak_bytes >= 1024"),
        (0.40 <= p4["ols_rho_ops30"]["slope"] <= 0.56, "panel4 rho ops30 slope out of range"),
        (p4["ols_sq_sample_bound"]["slope"] >= 0.85, "panel4 SQ sample bound slope < 0.85"),
        (p4["ml_cold_solves"] == 0 and p4["ml_beats_rho_count"] == 0, "panel4 ML beat rho"),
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
        and not ln.strip().startswith("#print")
        and "0 sorry" not in ln
        and "0 custom axioms" not in ln
        and "0 native_decide" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 165 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 107B verified: P1 24/24 (144/144, min_acc={p1['min_acc_overall']:.3f}, "
                    f"min_auc={p1['min_auc_overall']:.4f}), P2 FWHT 16/16 & GF(2) 16/16 vs ML 0/16, "
                    f"P3A 16/16 Parseval (err={p3a['max_parseval_err']:.2e}, max|Z|={p3a['max_abs_pooled_z']:.3f}), "
                    f"P3B 0/28 learned (max|Z|={p3b['max_abs_z_all']:.3f}, halving 0/28 vs oracle 28/28), "
                    f"P4 112/112 W=16 rho ({p4['max_rho_peak_bytes']} B, ops30 OLS={p4['ols_rho_ops30']['slope']:.3f}) "
                    f"vs SQ Wall OLS={p4['ols_sq_sample_bound']['slope']:.3f} (0/28 beat rho), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
