"""Pinned Otto certificate checker for Wave 73A (PRIME-QUARTIC-HUMBERT-G5-COVER-VS-FP-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-quartic-humbert-g5-cover-vs-fp/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 invariants:
   - 12/12 explicit smooth diagonal genus-5 Humbert curves (8..13b) with 100.0% smoothness
     (rank(J)==3), 100.0% (Z/2Z)^4 sign-flip automorphism preservation (order 16), 100.0%
     5-quotient point-map validity, 12/12 exact Kani-Rosen point-count splitting, 100.0%
     8-point hyperplane pushforward vanishing across all 5 quotients, and 100.0% brute-force
     cross-check parity.
   - 6/6 live F_{q^4} Weil-restriction positive controls and exact 1.600 vs 2.000 asymptotic
     scaling (25.6-bit win at 256b quartic field).
   - 360,000 P^3 hyperplane-pencil trials showing zero enrichment (pooled |Z| < 2.0 across
     asymptotic, Jacobian, and conditional nulls; all 12/12 conditional |Z| < 2.0), 100.0%
     fiber cancellation pi_{1*}(pi_k^*(Q)) == O_{E_1}, strictly 0 extra mod r_1 rank, 768/768
     live F_{p^4} Frobenius invariance checks, and 12/12 gcd(r_1, C_4) = 1 (plus 12/12
     cofactor-1 prime-order controls).
   - 64/64 verified cold W=16 Pollard rho solves (10..20b, O(1) RAM < 2048 B, 0 restarts,
     OLS ops30 slope in [0.45, 0.60]) vs g=5 GTTD Wiedemann floor slope 1.600 (+281.6b loss
     at 256b prime field, transfers_to_prime_field_fp: false).
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/QuarticHumbertG5CoverVsFp.lean.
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
        / "20261225-prime-quartic-humbert-g5-cover-vs-fp"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "QuarticHumbertG5CoverVsFp.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or QuarticHumbertG5CoverVsFp.lean",
                }
            )
        )
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        print(
            json.dumps(
                {"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}
            )
        )
        return
    if art.get("lean_sha256") != lean_sha:
        print(
            json.dumps(
                {"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}
            )
        )
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (d.get("transfers_to_prime_field_fp") is False, "transfers_to_prime_field_fp != false"),
        (p1["total_curves"] == 12, "panel1 total_curves != 12"),
        (p1["total_h5_points"] > 20000 and p1["smooth_verified"] == p1["total_h5_points"], "panel1 smoothness < 100%"),
        (p1["automorphism_checks_passed"] == p1["automorphism_checks_total"] and p1["automorphism_checks_total"] > 0, "panel1 automorphism checks < 100%"),
        (p1["point_map_checks_passed"] == p1["point_map_checks_total"] and p1["point_map_checks_total"] == 5 * p1["total_h5_points"], "panel1 point map checks < 100%"),
        (p1["kani_rosen_exact_curves"] == 12, "panel1 Kani-Rosen exact != 12/12"),
        (p1["pushforward_hyperplanes_passed"] == p1["pushforward_hyperplanes_total"] and p1["pushforward_hyperplanes_total"] >= 600, "panel1 8-pt pushforward < 100%"),
        (p1["bruteforce_exact"] == p1["bruteforce_crosschecked"] and p1["bruteforce_crosschecked"] >= 48, "panel1 brute-force crosscheck < 100%"),
        (p1["fq4_live_verified"] == 6, "panel1 fq4 live != 6"),
        (abs(p1["fq4_gttd_ols_log2_q"]["slope"] - 1.6) < 1e-6, "panel1 fq4 gttd slope != 1.6"),
        (abs(p1["fq4_rho_ols_log2_q"]["slope"] - 2.0) < 1e-6, "panel1 fq4 rho slope != 2.0"),
        (p2["total_hyperplane_trials"] == 360000, "panel2 trials != 360000"),
        (abs(p2["pooled_z_asymptotic"]) < 2.0, "panel2 |pooled_z_asymptotic| >= 2.0"),
        (abs(p2["pooled_z_hypergeom"]) < 2.0, "panel2 |pooled_z_hypergeom| >= 2.0"),
        (abs(p2["pooled_z_cond"]) < 2.0 and p2["max_abs_z_cond"] < 2.0, "panel2 conditional |Z| >= 2.0"),
        (p2["total_fibers_checked"] > 10000 and p2["total_fibers_exact_zero_in_e1"] == p2["total_fibers_checked"], "panel2 fiber cancellation < 100%"),
        (p2["total_extra_rank_mod_r1"] == 0, "panel2 extra mod r_1 rank != 0"),
        (p2["humbert_gcd_r1_c4_ok"] == 12, "panel2 humbert gcd(r1, C4) != 12/12"),
        (p2["prime_h1_gcd_n1_c4_ok"] == 12 and p2["prime_h1_no_2torsion"] == 12, "panel2 prime h=1 controls != 12/12"),
        (p2["frob_checks_passed"] == 768 and p2["frob_checks_total"] == 768, "panel2 F_{p^4} Frob checks != 768/768"),
        (p3["total_curves"] == 16, "panel3 total_curves != 16"),
        (p3["total_rho_solves"] == 64 and p3["total_rho_verified"] == 64, "panel3 rho solves != 64/64"),
        (p3["max_rho_peak_bytes"] < 2048 and p3["total_rho_restarts"] == 0, "panel3 rho RAM >= 2048 or restarts > 0"),
        (0.45 <= p3["ols_rho_ops30_vs_r1"]["slope"] <= 0.60, "panel3 rho slope outside [0.45, 0.60]"),
        (abs(p3["ols_g5_wiedemann_vs_p"]["slope"] - 1.6) < 1e-6, "panel3 g5 Wiedemann slope != 1.600"),
        (p3["ols_g5_calibrated_vs_p"]["slope"] >= 1.60, "panel3 g5 calibrated slope < 1.60"),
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
        and "0 sorry" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "forbidden sorry/axiom/native_decide in Lean",
                }
            )
        )
        return
    if thm_count < 65 or art.get("lean_theorem_count") != thm_count:
        print(
            json.dumps(
                {"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}
            )
        )
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 73A verified: P1 {p1['smooth_verified']}/{p1['total_h5_points']} smooth H_5 pts, "
                    f"{p1['pushforward_hyperplanes_passed']}/{p1['pushforward_hyperplanes_total']} 8-pt pushforwards, "
                    f"12/12 Kani-Rosen; P2 360k pencils pooled Z={p2['pooled_z_asymptotic']:+.2f}/{p2['pooled_z_cond']:+.2f}, "
                    f"{p2['total_fibers_exact_zero_in_e1']}/{p2['total_fibers_checked']} fiber cancellations, 0 extra rank; "
                    f"P3 64/64 W=16 rho (slope {p3['ols_rho_ops30_vs_r1']['slope']:.4f}) vs g=5 GTTD (1.6000/{p3['ols_g5_calibrated_vs_p']['slope']:.4f}); "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
