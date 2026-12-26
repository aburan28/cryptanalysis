"""Pinned Otto certificate checker for Wave 104B
(PRIME-MULTI-TARGET-BATCH-ECDLP-KUHN-STRUIK-20261225 / EXP-PBAT-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-multi-target-batch-ecdlp-kuhn-struik/results.json.
2. All Panel 1, Panel 2, Panel 3A, Panel 3B, and Panel 4 exact integrity gates:
   - Panel 1: 24 curves, 2040/2040 verified, OLS_T in [0.42, 0.58], speedup_t64 >= 5.5x
   - Panel 2: 16 curves, 1360/1360 verified, max_ratio_to_sqrt_tn <= 2.05, OLS in [0.45, 0.55]
   - Panel 3A: 28 curves, 560/560 verified, zero significant speedup across all cells,
     12b T=256 degradation >= 2.5x (Welch Z > 10)
   - Panel 3B: 28 curves, 1792 targets, 56448 pairs, 0/28 leaked, max |Z| < 3.5,
     additive positive control AUC >= 0.99 & min |Z| > 30
   - Panel 4: 112/112 verified O(1)-RAM negation Pollard rho, OLS in [0.44, 0.60]
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/MultiTargetBatchEcdlpKuhnStruikWall.lean.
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
        / "20261225-prime-multi-target-batch-ecdlp-kuhn-struik"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "MultiTargetBatchEcdlpKuhnStruikWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or MultiTargetBatchEcdlpKuhnStruikWall.lean",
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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    min_p3a_z = min(r["welch_z_vs_t1"] for r in p3a["by_bits_and_shift"])
    checks = [
        (p1["total_curves"] == 24, "panel1 total_curves != 24"),
        (p1["total_targets"] == 2040 and p1["total_verified"] == 2040, "panel1 != 2040/2040"),
        (0.42 <= p1["ols_tot_vs_log2_t"] <= 0.58, "panel1 ols_tot_vs_log2_t out of [0.42, 0.58]"),
        (-0.58 <= p1["ols_amort_vs_log2_t"] <= -0.42, "panel1 ols_amort_vs_log2_t out of [-0.58, -0.42]"),
        (p1["speedup_t64"] >= 5.5, "panel1 speedup_t64 < 5.5x"),
        (p2["total_curves"] == 16, "panel2 total_curves != 16"),
        (p2["total_targets"] == 1360 and p2["total_verified"] == 1360, "panel2 != 1360/1360"),
        (0.45 <= p2["ols_tot_vs_log2_t"] <= 0.55, "panel2 ols_tot_vs_log2_t out of [0.45, 0.55]"),
        (0.45 <= p2["ols_tot_vs_log2_n"] <= 0.55, "panel2 ols_tot_vs_log2_n out of [0.45, 0.55]"),
        (p2["max_ratio_to_sqrt_tn"] <= 2.05, "panel2 max_ratio_to_sqrt_tn > 2.05"),
        (p3a["total_curves"] == 28, "panel3a total_curves != 28"),
        (p3a["total_solves"] == 560 and p3a["total_verified"] == 560, "panel3a != 560/560"),
        (min_p3a_z > -2.0, f"panel3a unexpected speedup Z={min_p3a_z}"),
        (p3a["degradation_12b_t256_ratio"] >= 2.5, "panel3a 12b T=256 ratio < 2.5"),
        (p3a["degradation_12b_t256_welch_z"] > 10.0, "panel3a 12b T=256 Welch Z <= 10"),
        (p3b["total_curves"] == 28 and p3b["total_targets"] == 1792 and p3b["total_pairs"] == 56448, "panel3b counts mismatch"),
        (p3b["leaked_curves"] == 0, "panel3b leaked_curves != 0"),
        (p3b["max_abs_z"] < 3.5, "panel3b max_abs_z >= 3.5"),
        (p3b["pos_ctrl_mean_auc"] >= 0.99 and p3b["pos_ctrl_min_z"] > 30.0, "panel3b positive control failed"),
        (p4["single_rho_trials"] == 112 and p4["single_rho_verified"] == 112, "panel4 != 112/112"),
        (0.44 <= p4["single_rho_ols_vs_log2_n"] <= 0.60, "panel4 single_rho_ols out of [0.44, 0.60]"),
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
        if not ln.strip().startswith("--") and "0 `sorry`" not in ln and "no custom axioms" not in ln and "no `native_decide`" not in ln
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
                    f"Wave 104B verified: P1 2040/2040 DP rho ({p1['speedup_t64']:.2f}x at T=64, "
                    f"OLS_T={p1['ols_tot_vs_log2_t']:.3f}), P2 1360/1360 BSGS "
                    f"(max_ratio={p2['max_ratio_to_sqrt_tn']:.3f}), P3A 560/560 self-shift "
                    f"(min_Z={min_p3a_z:.2f}, 12bT256={p3a['degradation_12b_t256_ratio']:.2f}x), "
                    f"P3B 0/28 leaked across 56448 pairs (max|Z|={p3b['max_abs_z']:.2f}), "
                    f"P4 112/112 O(1) rho, {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
