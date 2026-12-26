"""Pinned Otto certificate checker for Wave 103A
(PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-SMALL-ROOTS-LLL-EC-WALL-20261225 / EXP-PCOP-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-coppersmith-howgrave-graham-ec/results.json.
2. All preregistered Panels 1..4 integrity gates:
   - Panel 1: 24/24 e=3 RSA HG norm satisfied & exact root recovery, LLL OLS slope < 0.15.
   - Panel 2: 24/24 partial-factor RSA (OLS < 0.15) & 24/24 bivariate small-root recoveries.
   - Panel 3A: 16/16 small curves P_DLP parity & N^(1/d) < 2; 0/28 cold curves satisfy S_3 HG norm
     at B3 (9x9 and 16x16) or B4; optimistic B4 relation-harvesting work OLS >= 0.72.
   - Panel 3B: 28,000 cold targets (0/28 small-x sig, max |Z| < 3.5) and 5,600 live S_3 LLL audits
     (0/28 sig, mean AUC in [0.48, 0.52], mean MI_bc <= 0.02, max |Z| < 3.5).
   - Panel 4: 112/112 W=16 negation Pollard rho verified solves, OLS in [0.44, 0.56],
     O(1) RAM < 2048 B, beating cold S_3 Coppersmith on 28/28 curves.
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/CoppersmithHowgraveGrahamEcWall.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-coppersmith-howgrave-graham-ec" / "results.json"
    lean_path = study_dir / "lean" / "CoppersmithHowgraveGrahamEcWall.lean"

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
        (p1["total_moduli"] == 24 and p1["hg_norm_satisfied"] == 24 and p1["verified_recoveries"] == 24, "panel1 e=3 RSA != 24/24"),
        (p1["lll_ops_ols"]["slope"] < 0.15, "panel1 LLL OLS slope >= 0.15"),
        (p2["factor_total"] == 24 and p2["factor_hg_norm_satisfied"] == 24 and p2["factor_verified"] == 24, "panel2 partial-factor != 24/24"),
        (p2["factor_lll_ops_ols"]["slope"] < 0.15, "panel2 factor OLS slope >= 0.15"),
        (p2["biv_total"] == 24 and p2["biv_hg_both_satisfied"] == 24 and p2["biv_verified"] == 24, "panel2 biv != 24/24"),
        (p3a["small_curves_total"] == 16 and p3a["small_curves_parity_ok"] == 16 and p3a["small_curves_collapsed_lt_2"] == 16, "panel3a small curves != 16/16"),
        (p3a["small_curves_max_coppersmith_bound_n"] < 2.0, "panel3a small max N^(1/d) >= 2"),
        (p3a["cold_curves_total"] == 28 and p3a["s3_m1_b3_satisfied"] == 0 and p3a["s3_m16_b3_satisfied"] == 0 and p3a["s3_m1_b4_satisfied"] == 0, "panel3a cold S3 HG satisfied != 0/28"),
        (p3a["s3_b4_optimistic_rel_work_ols"]["slope"] >= 0.72, "panel3a B4 rel-work OLS < 0.72"),
        (p3b["total_cold_targets"] == 28000 and p3b["small_x_sig_curves"] == 0 and p3b["max_small_x_abs_z"] < 3.5, "panel3b small-x null failed"),
        (p3b["total_lll_leakage_targets"] == 5600 and p3b["lll_sig_curves"] == 0 and p3b["max_lll_abs_z"] < 3.5, "panel3b LLL leakage Z failed"),
        (0.48 <= p3b["mean_lll_auc"] <= 0.52 and p3b["mean_lll_mi_bc"] <= 0.02, "panel3b AUC/MI out of null band"),
        (p4["rho_total_targets"] == 112 and p4["rho_verified"] == 112, "panel4 rho solves != 112/112"),
        (0.44 <= p4["rho_ops30_ols"]["slope"] <= 0.56 and p4["rho_max_peak_bytes"] < 2048, "panel4 rho OLS/RAM failed"),
        (p4["rho_beats_s3_curves"] == 28, "panel4 rho beats S3 != 28/28"),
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
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 103A verified: P1 24/24 e=3 RSA (OLS {p1['lll_ops_ols']['slope']:.4f}), "
                    f"P2 24/24 factor (OLS {p2['factor_lll_ops_ols']['slope']:.4f}) + 24/24 biv, "
                    f"P3A 16/16 P_DLP < 2 + 0/28 S3 HG norm + B4 rel-work OLS {p3a['s3_b4_optimistic_rel_work_ols']['slope']:.4f}, "
                    f"P3B AUC {p3b['mean_lll_auc']:.4f} MI {p3b['mean_lll_mi_bc']:.4f} max|Z| {p3b['max_lll_abs_z']:.2f}, "
                    f"P4 112/112 W=16 rho (OLS {p4['rho_ops30_ols']['slope']:.4f}, beats S3 28/28), "
                    f"P5 {thm_count} Core Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
