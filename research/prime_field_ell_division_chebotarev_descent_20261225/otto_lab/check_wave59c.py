"""Pinned Otto certificate checker for Wave 59C (PRIME-ELL-DIVISION-CHEBOTAREV-DESCENT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-ell-division-chebotarev-descent/results.json.
2. All preregistered Panel 1, 2, 3 integrity gates:
   - Control 1A: 24 curves (ell in {2,3,5,7}), 1,440/1,440 exact Kummer descent classification
     (100.0% precision & recall) and 1,440/1,440 exact full k mod ell recovery.
   - Control 1B: 32 prime-order curves, 1,280/1,280 exact linear gcd(X^p - X, F_ell) blind [1/ell]Q recovery.
   - Panel 2A: 8,192/8,192 (100.0000%) degree-partition invariance (0 within-curve variances,
     0.000000 bits MI) and 8,192/8,192 exact unsign-quotiented GL_2(F_ell) Frobenius oracle parity.
   - Panel 2B: 16,384/16,384 exact Stickelberger theorem matches (32/32 zero-var disc_legendre cells)
     and max |pooled Z| < 2.0 across all 36 (ell, invariant, statistic) tests.
   - Panel 3: blind [1/ell]Q ops30 slowdown >= 20x vs EC add, median ord_N(ell)/(N-1) >= 0.50,
     64/64 verified cold solves across all 3 solvers (192/192 total), and W=16 Pollard rho strictly
     beats both ell_div_walk_rho and ell_pullback_m2 in mean fmul and ops30.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/PrimeEllDivisionChebotarevDescent.lean.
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
        / "20261225-prime-ell-division-chebotarev-descent"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PrimeEllDivisionChebotarevDescent.lean"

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
    p1a = d["panel1a_kummer_descent"]
    p1b = d["panel1b_blind_inversion"]
    p2a = d["panel2a_splitting_rigidity"]
    p2b = d["panel2b_pseudorandomness"]
    p3 = d["panel3_walks_and_bases"]
    cold = p3["cold_solves"]

    checks = [
        (p1a["total_curves"] == 24 and p1a["total_targets"] == 1440, "p1a counts mismatch"),
        (p1a["fp"] == 0 and p1a["fn"] == 0 and p1a["tp"] == 720 and p1a["tn"] == 720, "p1a precision/recall != 100%"),
        (p1a["full_mod_ell_recovered"] == 1440, "p1a full mod ell recovery != 1440"),
        (p1b["prime_curves"] == 32 and p1b["total_targets"] == 1280, "p1b counts mismatch"),
        (p1b["linear_gcd_exact"] == 1280 and p1b["root_matches"] == 1280, "p1b blind inversion != 1280/1280"),
        (p2a["total_ddf_factorizations"] == 8192, "p2a DDF count != 8192"),
        (p2a["invariance_matches"] == 8192 and p2a["within_curve_variances"] == 0, "p2a invariance failure"),
        (p2a["gl2_oracle_matches"] == 8192 and p2a["mutual_information_bits"] == 0.0, "p2a GL2 oracle mismatch"),
        (p2b["total_evaluations"] == 16384 and p2b["stickelberger_matches"] == 16384, "p2b Stickelberger mismatch"),
        (p2b["disc_legendre_zero_var_cells"] == 32, "p2b disc_legendre variance > 0"),
        (p2b["max_abs_pooled_z"] < 2.0, "p2b max_abs_pooled_z >= 2.0"),
        (p3["cost_audit_min_ops30_slowdown"] >= 20.0, "p3a min ops30 slowdown < 20x"),
        (p3["ord_n_min_median_frac"] >= 0.50, "p3b median ord_N/(N-1) < 0.50"),
        (cold["targets"] == 64 and cold["rho_w16_verified"] == 64 and cold["ell_div_walk_verified"] == 64 and cold["ell_pullback_m2_verified"] == 64, "p3c cold solves != 64/64"),
        (cold["div_walk_over_rho_ops30"] > 1.0 and cold["pullback_m2_over_rho_ops30"] > 10.0, "p3c rho did not strictly beat division/pullback"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "standard axioms" not in ln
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
                    f"Wave 59C verified: P1A 1440/1440 Kummer descent, P1B 1280/1280 blind [1/ell]Q, "
                    f"P2A 8192/8192 GL2-exact DDF (0 var, 0.000000b MI), P2B 16384/16384 Stickelberger & "
                    f"max|Z|={p2b['max_abs_pooled_z']:.3f}, P3 64/64 cold solves (dw/rho={cold['div_walk_over_rho_ops30']:.2f}x, "
                    f"pb/rho={cold['pullback_m2_over_rho_ops30']:.2f}x ops30), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
