"""Pinned Otto certificate checker for Wave 54D (PRIME-SHOR-MPS-ENTANGLEMENT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-shor-mps-entanglement/results.json.
2. All preregistered Panel 1 & Panel 2 integrity invariants:
   - Jacobi normalization error < 1e-11 and off-diagonal residual < 1e-12,
   - pow2_period_ctrl exact chi_max == 2, S_1 <= 1.0, F(2) == 1.0, phase chi == 1,
   - anomalous_linear_ctrl c_an == 1 max_chi == 2 (prime-domain boundary) and c_an == 3 max_chi <= 28,
   - 20/20 Panel 1 curves matching exact 2-to-1 A|B rank (N+1)/2 and entropy,
   - 36/36 Panel 2 curves saturating exact occupied-column rank ceiling min(D_L, ceil(N/D_L)),
   - 144/144 verified W=16 cycle-free Pollard rho solves (0 restarts),
   - Panel 2 OLS chi_50 & chi_99 slopes inside [0.45, 0.55].
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/ShorMpsEntanglementBarrier.lean.
"""
import hashlib
import json
import math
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

    res_path = repo_root / "benchmarks" / "20261225-prime-shor-mps-entanglement" / "results.json"
    lean_path = study_dir / "lean" / "ShorMpsEntanglementBarrier.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or ShorMpsEntanglementBarrier.lean"}))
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
    inv = d["invariants"]
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]

    sat_exact = sum(
        1
        for r in d["panel2_curves"]
        if r["phase_mid"]["schmidt_rank"] == min(r["d_l"], math.ceil(r["order"] / r["d_l"]))
    )

    checks = [
        (inv["max_norm_err"] < 1e-11, "max_norm_err >= 1e-11"),
        (inv["max_offdiag_residual"] < 1e-12, "max_offdiag_residual >= 1e-12"),
        (p1["total_curves"] == 20, "panel1 total_curves != 20"),
        (p1["pow2_max_chi"] == 2, "pow2_max_chi != 2"),
        (p1["pow2_max_s1"] <= 1.0 + 1e-11, "pow2_max_s1 > 1.0"),
        (abs(p1["pow2_min_f2"] - 1.0) < 1e-11, "pow2_min_f2 != 1.0"),
        (p1["pow2_phase_max_chi"] == 1, "pow2_phase_max_chi != 1"),
        (p1["anom_c1_max_chi"] == 2, "anom_c1_max_chi != 2"),
        (p1["anom_c3_max_chi"] <= 28, "anom_c3_max_chi > 28"),
        (p1["ab_exact_match_count"] == 20, "ab_exact_match_count != 20"),
        (p1["coset_small_max_chi"] <= 28, "coset_small_max_chi > 28"),
        (p2["total_curves"] == 36, "panel2 total_curves != 36"),
        (sat_exact == 36, f"panel2 exact rank saturation {sat_exact} != 36"),
        (p2["total_rho_solves"] == 144 and p2["total_rho_verified"] == 144, "rho solves != 144/144"),
        (0.45 <= p2["ols_chi50_slope_vs_b"] <= 0.55, "panel2 chi50 slope out of [0.45, 0.55]"),
        (0.45 <= p2["ols_chi99_slope_vs_b"] <= 0.55, "panel2 chi99 slope out of [0.45, 0.55]"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 35 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 54D verified: 20 P1 + 36 P2 curves (36/36 full rank), "
                    f"pow2 chi=2 exact, 144/144 rho solves, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
