"""Pinned Otto certificate checker for Wave 81B
(PRIME-FGLM-RUR-MULTIPLICATION-MATRIX-QUOTIENT-DIM-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-fglm-rur-multiplication-matrix/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 18/18 exact D, commutativity, Stickelberger, lex GB parity, and root parity.
   - Panel 2: 14/14 structural S_3 Weil-descent (D=4 F_{p^2}, D=1 F_{p^3}); 9/9 live E(F_{p^3})
     verified with 100% commutativity & FGLM==RUR parity and live sub-rho slope < 0.40.
   - Panel 3: 196/196 cold E(F_p) Semaev slice ideals hit exact D==2|B|, 56/56 grevlex xcheck,
     196/196 commutativity, sparse==dense, Stickelberger, and root parity; FGLM slope ~3.00
     ([2.75, 3.20]) and Sparse-RUR slope ~2.00 ([1.85, 2.20]).
   - Panel 4: 112/112 rho + 28/28 curves (56/56 solves each) direct, Sparse-RUR, and FGLM
     verified; FGLM slope >= 1.15, RUR slope >= 0.90, and both lose to rho on 28/28 curves.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/FglmRurMultiplicationMatrix.lean.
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
        / "20261225-prime-fglm-rur-multiplication-matrix"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "FglmRurMultiplicationMatrix.lean"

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
    p3 = d["panel3_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["total_systems"] == 18 and p1["exact_dim_matches"] == 18 and p1["commutativity_matches"] == 18, "panel1 dim/comm != 18/18"),
        (p1["stickelberger_matches"] == 18 and p1["lex_gb_parity_matches"] == 18 and p1["root_parity_matches"] == 18, "panel1 parity != 18/18"),
        (p2["struct_count"] == 14 and p2["struct_all_ok"] and p2["fp2_const_dim"] == 4 and p2["fp3_s3_const_dim"] == 1, "panel2 struct gate failed"),
        (p2["fp3_live_curves"] == 9 and p2["fp3_live_all_verified"] and p2["fp3_live_comm_rate"] == 1.0 and p2["fp3_live_parity_rate"] == 1.0, "panel2 live F_{p^3} gate failed"),
        (p2["fglm_weil_ols"]["slope"] < 0.40 and p2["rur_weil_ols"]["slope"] < 0.40, "panel2 F_{p^3} slope >= 0.40"),
        (p3["total_trials"] == 196 and p3["exact_dim_2b_matches"] == 196 and p3["grevlex_xcheck_ok"] == 56, "panel3 D==2|B| != 196/196"),
        (p3["comm_matches"] == 196 and p3["sparse_dense_matches"] == 196 and p3["stickelberger_matches"] == 196 and p3["root_parity_matches"] == 196, "panel3 parity != 196/196"),
        (2.75 <= p3["fglm_core_slope_vs_b"]["slope"] <= 3.20 and 1.85 <= p3["rur_core_slope_vs_b"]["slope"] <= 2.20, "panel3 FGLM/RUR slopes out of bounds"),
        (p4["total_curves"] == 28 and p4["total_rho_verified"] == 112 and p4["total_fglm_verified"] == 28 and p4["total_rur_verified"] == 28 and p4["total_direct_verified"] == 28, "panel4 verification != 28/28"),
        (p4["fglm_slower_than_rho_count"] == 28 and p4["rur_slower_than_rho_count"] == 28, "panel4 FGLM/RUR not slower on 28/28"),
        (p4["fglm_ols_fmuls"]["slope"] >= 1.15 and p4["rur_ols_fmuls"]["slope"] >= 0.90, "panel4 FGLM/RUR slopes below threshold"),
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
        and not ln.strip().startswith("#print axioms")
        and "0 sorry" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 81B verified: P1 18/18 exact (FGLM {p1['fglm_core_slope_vs_d']['slope']:.2f} vs RUR {p1['rur_core_slope_vs_d']['slope']:.2f}), "
                    f"P2 14/14 struct + 9/9 F_{{p^3}} FGLM slope {p2['fglm_weil_ols']['slope']:.4f} (<0.40), "
                    f"P3 196/196 D==2|B| (FGLM {p3['fglm_core_slope_vs_b']['slope']:.3f}, RUR {p3['rur_core_slope_vs_b']['slope']:.3f}), "
                    f"P4 28/28 verified (FGLM {p4['fglm_ols_fmuls']['slope']:.3f}, RUR {p4['rur_ols_fmuls']['slope']:.3f} vs rho {p4['rho_ols_fmuls']['slope']:.3f}), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
