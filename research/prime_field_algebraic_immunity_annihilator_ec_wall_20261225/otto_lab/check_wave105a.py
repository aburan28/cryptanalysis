"""Pinned Otto certificate checker for Wave 105A (EXP-PAIM-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-algebraic-immunity-annihilator-ec/results.json.
2. All preregistered Panels 1, 2, 3A, 3B, and 4 integrity gates:
   - Panel 1: 24/24 high-degree low-AI Boolean functions (12 AI=1 deg n-1 monomial products,
     12 AI=2 deg >= n-2 planted functions), flat OLS 0.0000 vs n, 100% input verification.
   - Panel 2: 24/24 linear parity AI=1 and 24/24 planted quadratic AI=2 across 8..12b primes.
   - Panel 3A: 16/16 cold prime-order E(F_p) curves (p in [109, 509]) saturate optimal
     AI >= floor(n/2) with max_ker_dim_below_floor_half == 0 (0/16 low-AI curves).
   - Panel 3B: 28/28 cold 12..18b E(F_p) curves (28,000 targets) have dim ker == 0 at d in {1, 2}
     for both LSB(k) and MSB(k), 0/28 leaking curves, 0/28 cold solves, max |Z| < 3.5.
   - Panel 4: 112/112 verified W=16 negation Pollard rho solves beating Courtois-Meier on
     28/28 curves, with CM sparse OLS >= 1.80 and dense OLS >= 2.70.
3. Exact SHA-256, theorem count >= 150 (189), and zero sorry/axiom/native_decide in
   lean/AlgebraicImmunityAnnihilatorEcWall.lean.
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
        / "20261225-prime-algebraic-immunity-annihilator-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "AlgebraicImmunityAnnihilatorEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or AlgebraicImmunityAnnihilatorEcWall.lean",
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

    checks = [
        (p1["total_functions"] == 24 and p1["exact_recovered"] == 24, "panel1 recovery != 24/24"),
        (p1["monomial_ai1_ok"] == 12 and p1["planted_ai2_ok"] == 12, "panel1 family counts != 12+12"),
        (abs(p1["ai1_ols_vs_n"]["slope"]) < 1e-9 and abs(p1["ai2_ols_vs_n"]["slope"]) < 1e-9, "panel1 AI OLS not flat"),
        (p2["total_primes"] == 24 and p2["linear_ai1_ok"] == 24 and p2["quadratic_ai2_ok"] == 24, "panel2 != 24/24+24/24"),
        (p3a["total_curves"] == 16 and p3a["optimal_ai_saturated"] == 16 and p3a["low_ai_curves"] == 0, "panel3a saturation != 16/16"),
        (p3a["max_ker_dim_below_floor_half"] == 0, "panel3a nonzero kernel below floor(n/2)"),
        (p3b["total_curves"] == 28 and p3b["total_cold_targets"] == 28000, "panel3b curve/target counts mismatch"),
        (p3b["zero_ker_d12_curves"] == 28 and p3b["leaking_curves"] == 0 and p3b["cold_solves"] == 0, "panel3b leakage or nonzero d=1,2 ker"),
        (p3b["max_abs_z"] < 3.5 and 0.48 <= p3b["mean_auc"] <= 0.52 and p3b["mean_mi_bc_bits"] < 0.005, "panel3b null stats out of bounds"),
        (p4["total_curves"] == 28 and p4["rho_solves_verified"] == 112 and p4["rho_solves_total"] == 112, "panel4 rho != 112/112"),
        (p4["rho_beats_cm_curves"] == 28, "panel4 rho did not beat CM on 28/28 curves"),
        (p4["cm_central_mono_ols"]["slope"] >= 0.90 and p4["cm_sparse_ops_ols"]["slope"] >= 1.80 and p4["cm_dense_ops_ols"]["slope"] >= 2.70, "panel4 CM OLS slopes below floor"),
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
        and "zero `sorry`" not in ln
        and "zero custom axioms" not in ln
        and "zero `native_decide`" not in ln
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
                    f"Wave 105A verified: P1 24/24 high-deg low-AI, P2 24/24+24/24 F_p maps, "
                    f"P3A 16/16 cold E(F_p) saturate AI=floor(n/2) (max_ker_below=0), "
                    f"P3B 28/28 zero d=1,2 ker & 0/28 leak (AUC={p3b['mean_auc']:.4f}, MI_bc={p3b['mean_mi_bc_bits']:.5f}b, max|Z|={p3b['max_abs_z']:.3f}), "
                    f"P4 112/112 rho (slope={p4['rho_ops_ols']['slope']:.4f}, S={p4['rho_mean_s']:.3f}) beats CM 28/28 "
                    f"(sparse slope={p4['cm_sparse_ops_ols']['slope']:.4f}, dense={p4['cm_dense_ops_ols']['slope']:.4f}), "
                    f"{thm_count} Core Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
