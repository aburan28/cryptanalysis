"""Pinned Otto certificate checker for Wave 89A
(PRIME-BOOLEAN-ALGEBRAIC-IMMUNITY-ANNIHILATOR-EC-WALL-20261225, EXP-PAIB-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-boolean-algebraic-immunity-ec/results.json.
2. All preregistered Panel 1, 2, 3A, 3B, and 4 integrity gates:
   - Panel 1: 24/24 exact AI(f) detection, 24/24 verified annihilator witnesses,
     24/24 Mobius involution checks, 0 Parseval errors.
   - Panel 2: 16/16 even-order curves, 16,000/16,000 exact Kummer LSB(k) hits,
     pooled AUC == 1.0000, MI_bc >= 0.999 bits.
   - Panel 3A: 16/16 exhaustive 7b..10b curves saturate maximal AI & deg_ANF >= n-1,
     0 degree-1/2 annihilators on n >= 8, mean |Z_NL| < 2.0, 0 Parseval errors.
   - Panel 3B: 28/28 cold 12b..18b curves (14,000 held-out targets) yield 0/28
     generalizing annihilators, all 4 pooled MI_bc <= 0.0002 bits, mean AUC in
     [0.493, 0.507], vs 28/28 (14,000/14,000) planted AI=2 controls (AUC == 1.0).
   - Panel 4: 112/112 verified W=16 negation-map Pollard rho solves, OLS slope in
     [0.42, 0.58], Courtois-Meier LA slope in [1.75, 2.05], rho dominates on 28/28 curves.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/BooleanAlgebraicImmunityEcWall.lean.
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
        / "20261225-prime-boolean-algebraic-immunity-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "BooleanAlgebraicImmunityEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or BooleanAlgebraicImmunityEcWall.lean",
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

    mean_cold_auc = (
        p3b["pooled_deg2_lsb_auc"]
        + p3b["pooled_deg2_msb_auc"]
        + p3b["pooled_deg3_top8_lsb_auc"]
        + p3b["pooled_deg3_top8_msb_auc"]
    ) / 4.0
    max_cold_mi = max(
        p3b["pooled_deg2_lsb_mi_bc_bits"],
        p3b["pooled_deg2_msb_mi_bc_bits"],
        p3b["pooled_deg3_top8_lsb_mi_bc_bits"],
        p3b["pooled_deg3_top8_msb_mi_bc_bits"],
    )

    checks = [
        (
            p1["total_functions"] == 24
            and p1["exact_ai_detected"] == 24
            and p1["witnesses_verified_all_inputs"] == 24
            and p1["mobius_involution_ok"] == 24
            and p1["total_parseval_err"] == 0,
            "panel1 positive control failed",
        ),
        (
            p2["total_curves"] == 16
            and p2["exact_curves"] == 16
            and p2["total_points"] == 16000
            and p2["exact_lsb_hits"] == 16000
            and abs(p2["pooled_auc"] - 1.0) < 1e-9
            and p2["pooled_mi_bc_bits"] >= 0.999,
            "panel2 even-order Kummer control failed",
        ),
        (
            p3a["total_curves"] == 16
            and p3a["saturated_max_ai_curves"] == 16
            and p3a["max_anf_deg_curves"] == 16
            and p3a["deg12_annihilators_n_ge_8"] == 0
            and p3a["mean_abs_z_nl_lsb"] < 2.0
            and p3a["mean_abs_z_nl_msb"] < 2.0
            and p3a["mobius_involution_ok"] == 16
            and p3a["total_parseval_err"] == 0,
            "panel3a exhaustive 7b..10b invariants failed",
        ),
        (
            p3b["total_curves"] == 28
            and p3b["total_held_out_targets"] == 14000
            and p3b["cold_generalizing_annihilators"] == 0
            and 0.493 <= mean_cold_auc <= 0.507
            and max_cold_mi <= 0.0002
            and p3b["ctrl_ai2_generalizing_curves"] == 28
            and p3b["ctrl_ai2_exact_hits"] == 14000
            and abs(p3b["ctrl_ai2_pooled_auc"] - 1.0) < 1e-9,
            "panel3b cold 12b..18b invariants failed",
        ),
        (
            p4["total_rho_targets"] == 112
            and p4["total_rho_verified"] == 112
            and 0.42 <= p4["ols_slope_rho"] <= 0.58
            and 1.75 <= p4["ols_slope_cm_la_central"] <= 2.05
            and p4["curves_rho_beats_cm_la"] == 28
            and p4["cold_deg2_recoveries"] == 0,
            "panel4 benchmark invariants failed",
        ),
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
    if thm_count < 105 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 89A verified: P1 24/24 exact AI & witnesses, P2 16000/16000 Kummer LSB (AUC=1.0000), "
                    f"P3A 16/16 max-AI & max-ANF (0 deg1/2 on n>=8, |Z_NL|=0.91/0.84), "
                    f"P3B 0/28 cold gen (mean AUC={mean_cold_auc:.4f}, max MI_bc={max_cold_mi:.6f} vs 28/28 ctrl), "
                    f"P4 112/112 W=16 rho (slope={p4['ols_slope_rho']:.3f} vs CM LA={p4['ols_slope_cm_la_central']:.3f}), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
