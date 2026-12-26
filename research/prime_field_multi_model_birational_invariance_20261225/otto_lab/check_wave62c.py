"""Pinned Otto certificate checker for Wave 62C (PRIME-MULTI-MODEL-BIRATIONAL-INVARIANCE-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-multi-model-birational-invariance/results.json
   and lean/PrimeMultiModelBirational.lean.
2. All preregistered Panel 1, Panel 2, Panel 3, and Panel 4 invariants:
   - Panel 1: 32 curves, 12,800/12,800 (100.0%) birational round-trip & homomorphism parity,
     2,000/2,000 scalar-multiplication parity, Montgomery ladder >= 1.40x & Twisted Edwards
     extended >= 1.15x fmul/bit speedup over Short Weierstrass Jacobian at 1.0000x step count.
   - Panel 2: 24 curves, max |pooled Z| < 2.0 on both m=2,3 relation yield and Pearson/MI/FWHT
     pseudorandomness across all 7 models; 128/128 verified cold ECDLP solves with pooled rho
     slope in [0.40, 0.56] and pooled m=2 IC strictly worse.
   - Panel 3: 69/69 uncensored live msolve 0.11.0 F4 calls, 21/21 (100.0%) exact solution-set
     parity, Montgomery S_3 matching Weierstrass S_3 at [1.0, 1.0], and 4/5-var Edwards/Jacobi/
     Hessian blowing up peak Macaulay cells >= 20x.
   - Panel 4: >= 55 proved theorems, 0 sorry, zero custom axioms, zero native_decide in
     lean/PrimeMultiModelBirational.lean.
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
        / "20261225-prime-multi-model-birational-invariance"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PrimeMultiModelBirational.lean"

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

    checks = [
        (p1["total_curves"] == 32, "panel1 curve count != 32"),
        (p1["total_iso_checked"] == 12800 and p1["total_iso_passed"] == 12800, "panel1 iso != 12800/12800"),
        (p1["total_arith_checked"] == 2000 and p1["total_arith_passed"] == 2000, "panel1 arith != 2000/2000"),
        (p1["mont_vs_weier_speedup"] >= 1.40, "panel1 mont speedup < 1.40"),
        (p1["ed_vs_weier_speedup"] >= 1.15, "panel1 edwards speedup < 1.15"),
        (abs(p1["step_count_ratio"] - 1.0) < 1e-9, "panel1 step_count_ratio != 1.0"),
        (p2["total_curves"] == 24, "panel2 curve count != 24"),
        (p2["max_abs_rel_z"] < 2.0, "panel2 max_abs_rel_z >= 2.0"),
        (p2["max_abs_pseudo_z"] < 2.0, "panel2 max_abs_pseudo_z >= 2.0"),
        (p2["total_ecdlp_solves"] == 128 and p2["verified_ecdlp_solves"] == 128, "panel2 ecdlp != 128/128"),
        (0.40 <= p2["pooled_rho_ols"]["slope"] <= 0.56, "panel2 pooled rho slope out of range"),
        (p2["pooled_ic_ols"]["slope"] > p2["pooled_rho_ols"]["slope"], "panel2 ic slope <= rho slope"),
        (p3["total_instances"] == 21 and p3["parity_instances_ok"] == 21, "panel3 parity != 21/21"),
        (p3["total_msolve_calls"] == 69 and p3["uncensored_calls"] == 69, "panel3 msolve calls != 69/69"),
        (abs(p3["min_mont_cell_ratio"] - 1.0) < 1e-6 and abs(p3["max_mont_cell_ratio"] - 1.0) < 1e-6, "panel3 mont ratio != 1.0"),
        (p3["min_4var_cell_blowup"] >= 20.0, "panel3 min 4var blowup < 20x"),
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
                    f"Wave 62C verified: P1 12800/12800 iso ({p1['mont_vs_weier_speedup']:.2f}x Mont, "
                    f"{p1['ed_vs_weier_speedup']:.2f}x Ed fmul/bit, 1.0000x steps), "
                    f"P2 max|rel Z|={p2['max_abs_rel_z']:.3f}, max|pseudo Z|={p2['max_abs_pseudo_z']:.3f}, "
                    f"128/128 ECDLP, P3 69/69 msolve F4 (21/21 parity, Mont 1.000x, 4v+ "
                    f"{p3['min_4var_cell_blowup']:.1f}x..{p3['max_4var_cell_blowup']:.1f}x), "
                    f"P4 {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
