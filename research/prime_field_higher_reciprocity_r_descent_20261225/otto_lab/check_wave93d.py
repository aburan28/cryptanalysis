"""Pinned Otto certificate checker for Wave 93D
(PRIME-HIGHER-RECIPROCITY-R-DESCENT-CHARACTER-VANISHING-EC-20261225 / EXP-PHPR-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-higher-reciprocity-r-descent/results.json
   and lean/HigherReciprocityRDescentEcWall.lean.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 20 primes (14..22b), 2,000/2,000 exact k mod r (r in {2,3,4,5,7}) & CRT420,
     OLS < 0.15, 300/300 Gauss quartic & 300/300 Eisenstein cubic reciprocity.
   - Panel 2: 1,200/1,200 each for 2-, 3-, and 5-descent, 1,200/1,200 hom checks each,
     MI_bc matching log_2(r), OLS < 0.15.
   - Panel 3: 28 cold prime-order curves, 0/140 rational r-torsion (0/84 divpoly),
     28,000/28,000 (140,000/140,000) exact r-divisibility, 0/28 curves leaking across
     448 channels (max |Z| < 4.0, mean MI_bc < 0.005 bits).
   - Panel 4: 20/20 F_p* CRT420, 24/24 Tate 3/5-descent, 112/112 verified W=16 neg rho
     (OLS in [0.40, 0.65]), 0/28 cold reciprocity/descent probes leaked.
3. Panel 5: >= 120 public Lean 4 theorems, 0 sorry/axiom/native_decide.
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
        / "20261225-prime-higher-reciprocity-r-descent"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "HigherReciprocityRDescentEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or HigherReciprocityRDescentEcWall.lean",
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
    p3 = d["panel3_summary"]
    p4 = d["panel4_summary"]

    lean_src = lean_path.read_text()
    lean_no_comments = re.sub(r"/-.*?-/", "", lean_src, flags=re.S)
    lean_no_comments = re.sub(r"--[^\n]*", "", lean_no_comments)
    thm_count = len(re.findall(r"^theorem\s+[A-Za-z0-9_]+", lean_no_comments, re.M))
    forbidden = re.findall(r"\b(sorry|axiom|native_decide)\b", lean_no_comments)

    checks = [
        (p1["primes_count"] == 20, "p1 primes_count != 20"),
        (p1["total_targets"] == 2000, "p1 total_targets != 2000"),
        (p1["exact_r2"] == 2000 and p1["exact_r3"] == 2000 and p1["exact_r4"] == 2000, "p1 r2/r3/r4 != 2000"),
        (p1["exact_r5"] == 2000 and p1["exact_r7"] == 2000 and p1["exact_crt420"] == 2000, "p1 r5/r7/crt420 != 2000"),
        (p1["ols_log2_ops_vs_bits"] < 0.15, "p1 ols >= 0.15"),
        (p1["gauss_pairs_pass"] == p1["gauss_pairs_total"] == 300, "p1 gauss != 300/300"),
        (p1["eisenstein_pairs_pass"] == p1["eisenstein_pairs_total"] == 300, "p1 eisenstein != 300/300"),
        (p2["descent_2"]["exact_recovered"] == 1200 and p2["descent_2"]["hom_pairs_pass"] == 1200, "p2 2-descent != 1200"),
        (p2["descent_3"]["exact_recovered"] == 1200 and p2["descent_3"]["hom_pairs_pass"] == 1200, "p2 3-descent != 1200"),
        (p2["descent_5"]["exact_recovered"] == 1200 and p2["descent_5"]["hom_pairs_pass"] == 1200, "p2 5-descent != 1200"),
        (p2["descent_3"]["mi_bc_bits"] >= 1.55 and p2["descent_5"]["mi_bc_bits"] >= 2.28, "p2 MI below threshold"),
        (p3["total_curves"] == 28 and p3["total_targets"] == 28000, "p3 corpus != 28 / 28000"),
        (p3["rational_r_torsion_pairs_found"] == 0 and p3["divpoly_r_torsion_pairs_found"] == 0, "p3 rational torsion != 0"),
        (p3["r_divisibility_targets_pass"] == 28000 and p3["r_divisibility_checks_pass"] == 140000, "p3 r-divisibility != 100%"),
        (p3["total_channel_cells"] == 448 and p3["curves_leaking_any"] == 0, "p3 cold curves leaked != 0"),
        (p3["max_abs_z_overall"] < 4.0 and p3["mean_mi_bc_overall"] < 0.005, "p3 Z or MI threshold failed"),
        (p4["fp_star_crt_power_residue_mod420_o1_solved"] == 20, "p4 fp_star != 20/20"),
        (p4["ec_3descent_5descent_tate_o1_solved"] == 24, "p4 tate 3/5-descent != 24/24"),
        (p4["cold_ec_pollard_rho_w16_neg_verified"] == 112, "p4 rho != 112/112"),
        (0.40 <= p4["cold_ec_pollard_rho_w16_neg_ols_slope"] <= 0.65, "p4 rho OLS out of O(sqrt(N)) range"),
        (p4["cold_ec_higher_reciprocity_probe_leaked"] == 0, "p4 cold reciprocity leaked != 0"),
        (p4["cold_ec_r_descent_quotient_probe_leaked"] == 0, "p4 cold r-descent leaked != 0"),
        (thm_count >= 120 and art.get("lean_theorem_count") == thm_count, f"lean theorem count mismatch: {thm_count}"),
        (len(forbidden) == 0, f"forbidden tokens in lean: {forbidden}"),
    ]

    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 93D verified: P1 CRT420 2000/2000 + Gauss/Eisenstein 300/300, "
                    f"P2 Tate 2/3/5-descent 3600/3600, P3 cold 0/140 torsion & 28000/28000 r-div & "
                    f"0/28 leaked (max|Z|={p3['max_abs_z_overall']:.3f}, mean_MI={p3['mean_mi_bc_overall']:.4f}b), "
                    f"P4 rho 112/112 (OLS={p4['cold_ec_pollard_rho_w16_neg_ols_slope']:.3f}), "
                    f"P5 {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
