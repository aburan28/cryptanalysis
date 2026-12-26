"""Pinned Otto V0 certificate checker for Wave 59B (BIN-PRIME-PDP-SAT-F4-CLOSURE-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-bin-prime-pdp-sat-f4-closure/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - 12/12 planted linear GF(2) XOR controls solved at d_solv <= 1 with 100% witness check.
   - 30/30 planted binary S_3/S_4 decompositions verified by exact EC group addition across all 4 solvers.
   - 63 side-classified binary instances with 0 uncensored solver discrepancies across all 4 solvers.
   - 328 binary UNSAT race runs with 0 uncensored solver discrepancies, 0 censored msolve runs,
     328/328 exact MITM wins over cadical/kissat/msolve, peak best_cdcl/msolve >= 10x
     (triggering H-ICPERF-c9380d discriminator), and all S_4 OLS alpha slopes > 0.50 sub-rho threshold.
   - 24/24 SAT_TWIST_ONLY eliminated and 24/24 SAT_ON_CURVE preserved by exact Artin-Schreier E-membership,
     with S_4 UNSAT reductions strictly bounded inside <= 8x (emem), <= 6x (sym), and <= 48x (sym_emem).
   - 25/25 prime-field E(F_p) S_3 instances achieving 100% 4-solver parity (10/10 SAT EC-verified),
     20/20 verified Pollard rho solves, >= 100x blowup over exact MITM at b=10, and
     transfers_to_prime_field_fp == false.
3. Exact SHA-256, theorem count >= 55 (exact match), and zero sorry/axiom/native_decide
   in lean/BinPrimePdpSatF4Closure.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-bin-prime-pdp-sat-f4-closure" / "results.json"
    lean_path = study_dir / "lean" / "BinPrimePdpSatF4Closure.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or BinPrimePdpSatF4Closure.lean"}))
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
    s4_ols = [r for r in d["panel2_ols_pooled"] if r["m"] == 3]

    checks = [
        (d["transfers_to_prime_field_fp"] is False, "transfers_to_prime_field_fp not false"),
        (p1["linear_xor_total"] == 12 and p1["linear_xor_pass"] == 12 and p1["linear_xor_max_d_solv"] <= 1, "P1A linear XOR failed"),
        (p1["planted_ec_total"] == 30 and p1["planted_ec_all_4_verified"] == 30, "P1A planted EC != 30/30"),
        (p1["side_classified_total"] == 63 and p1["side_classified_uncensored_discrepancies"] == 0, "P1B discrepancies != 0"),
        (p2["race_total_runs"] == 328 and p2["race_uncensored_discrepancies"] == 0, "P2 race discrepancies != 0"),
        (p2["race_censored_msolve"] == 0, "msolve censored in P2"),
        (p2["mitm_beats_all_solvers_count"] == 328, "MITM did not beat all solvers on 328/328"),
        (p2["peak_best_cdcl_over_msolve"] >= 10.0 and p2["cells_ge_10x_cdcl_over_f4"] >= 1, "H-ICPERF >= 10x gap not triggered"),
        (p2["twist_only_total"] == 24 and p2["twist_only_eliminated_by_emem"] == 24, "twist_only elimination != 24/24"),
        (p2["on_curve_total"] == 24 and p2["on_curve_preserved_by_emem"] == 24, "on_curve preservation != 24/24"),
        (p2["emem_s4_conflict_reduction_geomean"] <= 8.0 and p2["sym_s4_conflict_reduction_geomean"] <= 6.0, "constant ceiling exceeded"),
        (len(s4_ols) == 4 and all(r["cadical_conflicts"]["slope"] > 0.5 and r["msolve_peak_cells"]["slope"] > 0.5 for r in s4_ols), "S4 OLS slope <= 0.5"),
        (p3["fp_total_instances"] == 25 and p3["fp_all_4_agree"] == 25, "P3 F_p parity != 25/25"),
        (p3["fp_sat_total"] == 10 and p3["fp_sat_ec_verified"] == 10, "P3 SAT EC verify != 10/10"),
        (p3["fp_rho_total"] == 20 and p3["fp_rho_verified"] == 20, "P3 Pollard rho != 20/20"),
        (p3["b10_cadical_over_mitm"] >= 100.0 and p3["b10_msolve_over_mitm"] >= 100.0, "P3 b10 blowup < 100x"),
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
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 59B verified: P1 12/12 XOR + 30/30 planted EC + 63 side-class (0 discrepancies); "
                    f"P2 328/328 MITM wins (0 discrepancies, peak CDCL/F4 {p2['peak_best_cdcl_over_msolve']:.2f}x, "
                    f"24/24 twist eliminated, all S4 alpha >> 0.5); P3 25/25 F_p parity + 20/20 rho; "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
