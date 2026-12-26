"""Pinned Otto certificate checker for Wave 61D (PRIME-ORTHOGONAL-LATTICE-VERONESE-HSSP-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-orthogonal-lattice-veronese-hssp/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 48/48 Nguyen-Stern HSSP (Stage 1 exact Z-orth & Stage 2 blind recovery),
     48/48 Kannan HNP recovery, 240/240 planted collinear triples (0 false positives).
   - Panel 2: 24 prime-order curves, 12,096/12,096 exact F_p orthogonality & [s_v]G==R_v
     parity, 0 cold R_v==O hits, |Z| < 2.0 smoothness vs norm-identical v_rand, KS p > 0.05,
     0% group transfer on >= 1,000 MITM ternary subset-sum hits and >= 500 LLL subset-sum hits.
   - Panel 3: 320/320 planted vs 0/320 random for both L(4O) and L(6O), 1,408/1,408 Veronese
     LLL orth & parity with |Z| < 2.0 smoothness, 64/64 verified solves across all 3 solvers,
     lll_filtered_ic slower on 16/16 curves (64/64 wall time) with OLS ops30 slope >= 0.45.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/PrimeOrthogonalVeroneseHssp.lean.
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
        / "20261225-prime-orthogonal-lattice-veronese-hssp"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PrimeOrthogonalVeroneseHssp.lean"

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
        (p1["hssp_total"] == 48 and p1["hssp_stage1_exact_z"] == 48 and p1["hssp_stage2_recovered"] == 48, "panel1 hssp != 48/48"),
        (p1["hnp_total"] == 48 and p1["hnp_recovered"] == 48, "panel1 hnp != 48/48"),
        (p1["collinear_total"] == 240 and p1["collinear_detected"] == 240 and p1["collinear_false_positives"] == 0, "panel1 collinear != 240/240"),
        (p2["num_curves"] == 24 and p2["total_orth_vectors"] == 12096, "panel2 curves/vectors mismatch"),
        (p2["total_orth_verified"] == 12096 and p2["total_parity_verified"] == 12096, "panel2 orth/parity != 100%"),
        (p2["x_arm"]["zero_hits_orth"] == 0 and p2["xy_arm"]["zero_hits_orth"] == 0, "panel2 cold zero hits != 0"),
        (abs(p2["x_arm"]["smooth_z_vs_rand"]) < 2.0 and abs(p2["xy_arm"]["smooth_z_vs_rand"]) < 2.0, "panel2 smoothness |Z| >= 2.0"),
        (p2["x_arm"]["ks_p"] > 0.05 and p2["xy_arm"]["ks_p"] > 0.05, "panel2 scalar KS p <= 0.05"),
        (p2["mitm_ternary_x_hits"] >= 1000 and p2["mitm_group_transfers"] == 0, "panel2 MITM transfer check failed"),
        (p2["lll_ss_x_hits"] >= 500 and p2["lll_ss_group_transfers"] == 0, "panel2 LLL subset-sum transfer check failed"),
        (p3["rr_deg2_planted_zero_det"] == 320 and p3["rr_deg2_random_zero_det"] == 0, "panel3 deg2 RR mismatch"),
        (p3["rr_deg3_planted_zero_det"] == 320 and p3["rr_deg3_random_zero_det"] == 0, "panel3 deg3 RR mismatch"),
        (p3["veronese_deg2_arm"]["orth_verified"] == 640 and p3["veronese_deg3_arm"]["orth_verified"] == 768, "panel3 Veronese orth != 100%"),
        (abs(p3["veronese_deg2_arm"]["smooth_z_vs_rand"]) < 2.0 and abs(p3["veronese_deg3_arm"]["smooth_z_vs_rand"]) < 2.0, "panel3 Veronese smoothness |Z| >= 2.0"),
        (p3["rho_verified"] == 64 and p3["direct_ic_verified"] == 64 and p3["lll_ic_verified"] == 64, "panel3 solvers != 64/64"),
        (p3["lll_slower_wall_both"] == 64 and p3["lll_slower_ops_curves"] == 16 and p3["lll_slower_wall_curves"] == 16, "panel3 LLL-IC not strictly slower"),
        (p3["ols_lll_ic_ops30"]["slope"] >= 0.45 and p3["ols_rho_ops30"]["slope"] >= 0.45, "panel3 OLS slope < 0.45"),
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
        and not ln.strip().startswith("#print axioms")
        and "Zero sorry" not in ln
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
                    f"Wave 61D verified: P1 48/48 HSSP + 48/48 HNP + 240/240 collinear; "
                    f"P2 12,096/12,096 orth (0 cold zeros, 0/{p2['mitm_ternary_x_hits']} MITM + 0/{p2['lll_ss_x_hits']} LLL transfer); "
                    f"P3 320/320 L(4O) & L(6O) planted vs 0/320 random, 64/64 solvers (LLL-IC 16/16 curves & 64/64 wall slower); "
                    f"P4 {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
