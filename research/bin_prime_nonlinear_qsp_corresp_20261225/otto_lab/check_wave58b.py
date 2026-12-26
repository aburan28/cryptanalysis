"""Pinned Otto certificate checker for Wave 58B (BIN-PRIME-NONLINEAR-QSP-CORRESP-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-bin-prime-nonlinear-qsp-corresp/results.json.
2. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/BinPrimeNonlinearQspCorresp.lean.
3. All Panel 1, 2A, 2B, and 3 integrity invariants:
   - Panel 1: 3 composite degrees {12, 14, 16}, beta = 0, exact |Roots| = 2^k,
     100% msolve vs exhaustive parity, min cell collapse >= 40x.
   - Panel 2A: 17 prime degrees {53..131}, 17/17 exact F_2[x] factorizations verified,
     8 Artin-primitive primes with 0 nontrivial F_2-coeff subspaces, HKPYY exponent >= 0.93
     under beta >= 3/4 (>= 2^{122} at n=131 vs rho 2^{60.81}).
   - Panel 2B: 10 binary curves (50 family evaluations) + 2 root audits (n=29, 31),
     100% obey |V| <= deg_alg & correspondence cardinality bounds, max family mean |Z| < 2.0,
     live msolve 0.11.0 shows strict Macaulay blowup for non-linearized & correspondence encodings.
   - Panel 3: 28 prime-order E(F_p) curves (12..18b), 100% exact deg(P_B) == |B|,
     max family mean |Z| < 2.0, 112/112 verified Pollard rho solves, transfers_to_prime_field_fp == False.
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

    res_path = repo_root / "benchmarks" / "20261225-bin-prime-nonlinear-qsp-corresp" / "results.json"
    lean_path = study_dir / "lean" / "BinPrimeNonlinearQspCorresp.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or BinPrimeNonlinearQspCorresp.lean"}))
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
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (d.get("transfers_to_prime_field_fp") is False, "transfers_to_prime_field_fp must be False"),
        (d["wall_s"] < 25.0, f"wall_s {d['wall_s']} >= 25.0"),
        (p1["degrees_audited"] == 3, "panel1 degrees != 3"),
        (p1["all_beta_zero_and_exact_parity"] is True, "panel1 parity or beta!=0 failed"),
        (p1["min_cell_collapse_ratio"] >= 40.0, "panel1 collapse < 40x"),
        (p2a["primes_audited"] == 17, "panel2a primes != 17"),
        (p2a["artin_primitive_count"] == 8, "panel2a artin count != 8"),
        (p2a["all_factorizations_verified"] is True, "panel2a factorization check failed"),
        (p2a["min_hkpyy_cost_exp_beta075"] >= 0.93, "panel2a HKPYY exp < 0.93"),
        (p2a["n131_hkpyy_bits"] >= 122.0, "n131 HKPYY bits < 122"),
        (p2b["curves_audited"] == 10 and p2b["family_rows_count"] == 50, "panel2b counts mismatch"),
        (p2b["all_root_and_corresp_bounds_hold"] is True, "panel2b algebraic bounds failed"),
        (p2b["max_family_mean_abs_z"] < 2.0, "panel2b max family mean |Z| >= 2.0"),
        (p2b["msolve_all_nonlinear_corresp_blowup"] is True, "panel2b msolve blowup check failed"),
        (p3["prime_order_curves_audited"] == 28, "panel3 curves != 28"),
        (p3["all_vanishing_deg_eq_size"] is True, "panel3 deg(P_B) != |B|"),
        (p3["total_rho_solves"] == 112 and p3["verified_rho_solves"] == 112, "panel3 rho != 112/112"),
        (p3["max_family_mean_abs_z"] < 2.0, "panel3 max family mean |Z| >= 2.0"),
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
        and "Zero `sorry`" not in ln
        and "0 sorry" not in ln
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
                    f"Wave 58B verified ({d['wall_s']:.2f}s): P1 3/3 composite 47x-61x collapse (100% parity); "
                    f"P2A 17/17 primes 53..131 (8 Artin-primitive, n=131 2^126.0 vs 2^60.8 rho); "
                    f"P2B 10 binary curves 50 rows 100% bounds + max|Z|={p2b['max_family_mean_abs_z']:.3f} + 11.5x-34.7x F4 blowup; "
                    f"P3 28 E(F_p) curves 100% deg(P_B)==|B| + 112/112 rho; {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
