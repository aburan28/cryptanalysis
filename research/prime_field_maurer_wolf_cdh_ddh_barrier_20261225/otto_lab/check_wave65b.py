"""Pinned Otto certificate checker for Wave 65B (PRIME-MAURER-WOLF-CDH-DDH-BARRIER-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-maurer-wolf-cdh-ddh-barrier/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 16/16 prime-order curves (14..24b), 64/64 verified Maurer-Wolf [k_rec]G==Q solves,
     64/64 verified W=16 Pollard rho solves, 16/16 B-smooth cyclic auxiliary curves E_aux(F_N),
     CDH-query OLS slope < 0.25 vs Pollard rho slope in [0.44, 0.56], and 24b rho/CDH > 2.0x.
   - Panel 2: 12/12 supersingular k=2 Tate pairing curves at AUC==1.000 (100% advantage, 0 FP/FN),
     and 12/12 even-order 2|#E 2-descent curves at 100% homomorphism parity and AUC in [0.735, 0.765].
   - Panel 3: 32 prime-order curves (12..20b), 65,536 triples (32,768 real + 32,768 random),
     0/8 coordinate/algebraic/statistical distinguishers exceeding chance
     (all AUC in [0.49, 0.51], max |pooled Z| < 2.0), and approx-CDH held-out R^2 <= 0.005.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/MaurerWolfCdhDdhBarrier.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-maurer-wolf-cdh-ddh-barrier" / "results.json"
    lean_path = study_dir / "lean" / "MaurerWolfCdhDdhBarrier.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or MaurerWolfCdhDdhBarrier.lean"}))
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
        (p1["total_curves"] == 16 and p1["total_solves"] == 64, "panel1 counts != 16 curves / 64 solves"),
        (p1["mw_verified"] == 64 and p1["rho_verified"] == 64, "panel1 verification != 64/64"),
        (p1["all_aux_smooth"] is True, "panel1 non-smooth aux curve"),
        (p1["mw_cdh_ols"]["slope"] < 0.25, "panel1 mw_cdh_ols slope >= 0.25"),
        (0.44 <= p1["rho_steps_ols"]["slope"] <= 0.56, "panel1 rho_steps_ols slope outside [0.44, 0.56]"),
        (p1["bits_24_rho_over_cdh"] > 2.0, "panel1 24b rho/cdh ratio <= 2.0"),
        (p2["ss_curves"] == 12 and p2["ss_auc"] == 1.0 and p2["ss_advantage"] == 1.0, "panel2 ss pairing != 1.0"),
        (p2["even_curves"] == 12 and p2["even_hom_verified"] == p2["even_hom_total"], "panel2 even hom failed"),
        (0.735 <= p2["even_auc"] <= 0.765 and 0.47 <= p2["even_advantage"] <= 0.53, "panel2 even auc/adv out of band"),
        (p3["total_curves"] == 32 and p3["total_triples"] == 65536, "panel3 counts != 32 curves / 65536 triples"),
        (p3["exceed_chance_count"] == 0, "panel3 distinguisher exceeded chance"),
        (0.49 <= p3["min_auc"] and p3["max_auc"] <= 0.51, "panel3 AUC outside [0.49, 0.51]"),
        (p3["max_abs_pooled_z"] < 2.0, "panel3 max |pooled Z| >= 2.0"),
        (p3["pooled_approx_cdh_r2"] <= 0.005, "panel3 approx-CDH R^2 > 0.005"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--")
        and "0 sorry" not in ln
        and "standard axioms" not in ln
        and not ln.strip().startswith("#print axioms")
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 65B verified: P1 64/64 MW (slope {p1['mw_cdh_ols']['slope']:.4f}) vs 64/64 rho ({p1['rho_steps_ols']['slope']:.4f}, "
                    f"{p1['bits_24_rho_over_cdh']:.2f}x at 24b), P2 SS AUC={p2['ss_auc']:.4f} & Even AUC={p2['even_auc']:.4f}, "
                    f"P3 0/8 exceed chance (AUC [{p3['min_auc']:.4f},{p3['max_auc']:.4f}], max|Z|={p3['max_abs_pooled_z']:.3f}), "
                    f"P4 {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
