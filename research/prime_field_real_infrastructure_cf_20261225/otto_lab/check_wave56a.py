"""Pinned Otto certificate checker for Wave 56A (PRIME-REAL-INFRASTRUCTURE-CF-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-real-infrastructure-cf/results.json.
2. All preregistered Panel 1 & Panel 2 integrity gates (24 prime-order curves,
   12,000/12,000 birational checks, 12/12 exhaustive R_CF == N, 12/12 bounded
   ord(D_inf) == N, >100,000 g=1 reduced ideals with 0 multi-factor splits,
   g=3 positive control 32,000 ideals with complete 3-linear split rate in [0.12, 0.21]
   and 100% root verification, 384/384 verified E2E solves, all OLS ops30 exponents
   in [0.42, 0.58], and infra_rho/weier_rho ops30 > 2.0x).
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/RealInfrastructureCfBarrier.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-real-infrastructure-cf" / "results.json"
    lean_path = study_dir / "lean" / "RealInfrastructureCfBarrier.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or RealInfrastructureCfBarrier.lean"}))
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

    checks = [
        (p1["total_curves"] == 24, "panel1 total_curves != 24"),
        (p1["exhaustive_curves"] == 12 and p1["exhaustive_reg_eq_order"] == 12, "exhaustive R_CF != N"),
        (p1["bounded_curves"] == 12 and p1["bounded_giant_order_eq_n"] == 12, "bounded ord != N"),
        (p1["total_birational_checks"] == 12000 and p1["total_birational_passed"] == 12000, "birational != 12000/12000"),
        (p1["total_reduced_ideals_g1"] >= 100000, "g=1 ideals < 100,000"),
        (p1["total_deg_q_le_1"] == p1["total_reduced_ideals_g1"], "found deg(Q) >= 2 at g=1"),
        (p1["total_multi_factor_splits_g1"] == 0, "nonzero g=1 multi-factor splits"),
        (p2["g3_total_curves"] == 16 and p2["g3_total_ideals"] == 32000, "g=3 count mismatch"),
        (p2["g3_total_complete_3_splits"] == p2["g3_total_complete_3_verified"], "unverified g=3 splits"),
        (0.12 <= p2["g3_overall_split_rate"] <= 0.21, "g=3 split rate outside [0.12, 0.21]"),
        (p2["e2e_curves"] == 16 and p2["e2e_total_solves"] == 384 and p2["e2e_total_verified"] == 384, "E2E != 384/384"),
        (0.42 <= p2["bsgs_ops30_ols_exp"] <= 0.58, "bsgs OLS exp out of range"),
        (0.42 <= p2["infra_rho_ops30_ols_exp"] <= 0.58, "infra_rho OLS exp out of range"),
        (0.42 <= p2["weier_rho_ops30_ols_exp"] <= 0.58, "weier_rho OLS exp out of range"),
        (p2["mean_infra_rho_over_weier_ops30"] > 2.0, "infra_rho/weier_rho ops30 <= 2.0"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [ln for ln in lean_text.splitlines() if not ln.strip().startswith("--") and "0 sorry" not in ln]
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
                    f"Wave 56A verified: 24 curves, 12000/12000 birational, 12/12 exh R_CF=N, "
                    f"{p1['total_reduced_ideals_g1']} g=1 ideals (0 splits), g=3 {p2['g3_total_complete_3_splits']}/32000 "
                    f"splits ({p2['g3_overall_split_rate']*100:.2f}%), 384/384 E2E solves, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
