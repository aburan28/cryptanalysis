"""Pinned Otto V0 certificate checker for Wave 108A
(PRIME-MAURER-WOLF-CDH-TO-ECDLP-AUXILIARY-CURVE-REDUCTION-EC-WALL-20261225, EXP-PMWF-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-maurer-wolf-cdh-aux-curve-reduction-ec/results.json.
2. Exact SHA-256, public theorem count >= 165, and zero sorry/axiom/native_decide in
   lean/MaurerWolfCdhAuxCurveReductionEcWall.lean.
3. All preregistered Panel 1, 2A, 2B, 3A, 3B, and 4 integrity gates.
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
        / "20261225-prime-maurer-wolf-cdh-aux-curve-reduction-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "MaurerWolfCdhAuxCurveReductionEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or MaurerWolfCdhAuxCurveReductionEcWall.lean",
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
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["total_curves"] == 24 and p1["verified_count"] == 24, "Panel 1 MW solves != 24/24"),
        (p1["nonsmooth_nm1_count"] == 24, "Panel 1 non-smooth N-1 != 24/24"),
        (p1["max_aux_qmax"] <= 37, "Panel 1 aux q_max > 37"),
        (p1["cdh_query_ols"] < 0.30, "Panel 1 CDH query OLS >= 0.30"),
        (p1["matched_rho_verified"] == 24, "Panel 1 matched rho != 24/24"),
        (p2a["total_pairs"] == 2400 and p2a["cdh_from_sqdh_exact"] == 2400, "Panel 2A CDH<-SQDH != 2400/2400"),
        (p2a["sqdh_from_cdh_exact"] == 2400, "Panel 2A SQDH<-CDH != 2400/2400"),
        (p2b["total_curves"] == 16 and p2b["verified_count"] == 16, "Panel 2B smooth N-1 != 16/16"),
        (p2b["max_nm1_qmax"] <= 37, "Panel 2B N-1 q_max > 37"),
        (p2b["cdh_query_ols"] < 0.30, "Panel 2B CDH query OLS >= 0.30"),
        (p3a["total_curves"] == 28 and p3a["aux_found_count"] == 28, "Panel 3A aux abundance != 28/28"),
        (p3a["max_aux_qmax"] <= 37, "Panel 3A aux q_max > 37"),
        (p3a["exact_hit_leaking_curves"] == 0, "Panel 3A exact hit leaking curves != 0"),
        (p3a["leaking_curves_lsb_sq"] == 0 and p3a["leaking_curves_qr_lift"] == 0, "Panel 3A cold leakage != 0/28"),
        (p3a["max_abs_z_x2_vs_lsb_sq"] < 3.5 and p3a["max_abs_z_x_vs_qr_lift"] < 3.5, "Panel 3A max |Z| >= 3.5"),
        (p3a["cold_mw_solved_count"] == 0, "Panel 3A cold MW solves != 0/28"),
        (p3b["total_curves"] == 28 and p3b["explicit_dlogs_computed"] == 28000, "Panel 3B explicit dlogs != 28000"),
        (p3b["leaking_curves_count"] == 0 and p3b["cold_coord_aux_solves"] == 0, "Panel 3B naive E_aux(x(Q)) leaked or solved"),
        (p3b["max_abs_z_uvis_vs_msb_k"] < 3.5 and p3b["max_abs_z_pearson_uvis_k"] < 3.5, "Panel 3B max |Z| >= 3.5"),
        (p4["total_curves"] == 28 and p4["total_targets"] == 112 and p4["total_verified"] == 112, "Panel 4 Rho != 112/112"),
        (p4["ram_bytes"] < 1024, "Panel 4 Rho RAM >= 1 KiB"),
        (0.35 <= p4["rho_ops_ols"] <= 0.65, "Panel 4 Rho OLS out of Theta(sqrt(N)) range"),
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
    if thm_count < 165 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 108A verified: P1 MW E_aux 24/24 (OLS {p1['cdh_query_ols']:.4f} vs rho {p1['matched_rho_ols']:.4f}), "
                    f"P2A CDH<=>SQDH 2400/2400, P2B F_N* 16/16 (OLS {p2b['cdh_query_ols']:.4f}), "
                    f"P3A E_aux abundance 28/28 ({p3a['mean_aux_search_ms']:.2f}ms mean) vs 0/28 cold leakage & 0/28 cold MW solves, "
                    f"P3B naive E_aux(x(Q)) 28000/28000 dlogs (0/28 leak, 0/28 solves), "
                    f"P4 Rho 112/112 ({p4['ram_bytes']} B, OLS {p4['rho_ops_ols']:.4f}), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
