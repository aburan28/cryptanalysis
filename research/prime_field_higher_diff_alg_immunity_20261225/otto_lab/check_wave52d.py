"""Pinned Otto certificate checker for Wave 52D (PRIME-HIGHER-DIFF-ALG-IMMUNITY-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-higher-diff-alg-immunity/results.json.
2. All preregistered Panel 1, 2A, 2B, and 3 integrity invariants (32 curves,
   28,672 F_p & 65,536 F_2 higher-order differentials, 0 iterative/binomial
   mismatches, 100% degree-D polynomial & ANF controls, 12/12 Boolean AI curves
   with planted degree-2 control AI=2, 287/287 non-zero-sum natural L(dO) cells
   exact AI=|B|+1 and 96/96 zero-sum Abel-Jacobi controls exact AI=|B|,
   Niederreiter T/2 saturation over F_p and F_2, degree-16 LFSRs, 7/7 anomalous
   Smart p-adic lift L=2, noisy-periodic Stamp-Martin collapse, 128/128 verified
   W=16 Pollard rho solves).
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/HigherDiffAlgImmunity.lean.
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
        / "20261225-prime-higher-diff-alg-immunity"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "HigherDiffAlgImmunity.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or HigherDiffAlgImmunity.lean",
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
            json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"})
        )
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (p1["total_curves"] == 32, "panel1 total_curves != 32"),
        (p1["total_fp_evals"] == 28672, "panel1 total_fp_evals != 28672"),
        (p1["total_xor_evals"] == 65536, "panel1 total_xor_evals != 65536"),
        (p1["fp_crosscheck_mismatches"] == 0, "panel1 fp_crosscheck_mismatches != 0"),
        (p1["max_fp_vanish_rate"] < 0.002, "panel1 max_fp_vanish_rate >= 0.002"),
        (p1["max_xor_pooled_bias"] < 0.035, "panel1 max_xor_pooled_bias >= 0.035"),
        (p1["poly_control_all_exact"] is True, "panel1 poly_control_all_exact failed"),
        (p1["anf_control_all_exact"] is True, "panel1 anf_control_all_exact failed"),
        (p2a["total_curves"] == 12, "panel2a total_curves != 12"),
        (p2a["planted_all_ai_eq_2"] is True, "panel2a planted_all_ai_eq_2 failed"),
        (p2a["ec_matches_null_count"] == 12, "panel2a ec_matches_null_count != 12"),
        (p2b["natural_cells_total"] == 288, "panel2b natural_cells_total != 288"),
        (
            p2b["natural_non_zero_sum_all_exact"] is True,
            "panel2b natural_non_zero_sum_all_exact failed",
        ),
        (p2b["zero_sum_cells_total"] == 96, "panel2b zero_sum_cells_total != 96"),
        (p2b["zero_sum_all_exact"] is True, "panel2b zero_sum_all_exact failed"),
        (
            0.95 <= p3["fp_mean_lc_ratio"] <= 1.05,
            "panel3 fp_mean_lc_ratio out of [0.95, 1.05]",
        ),
        (
            0.95 <= p3["f2_mean_lc_ratio"] <= 1.05,
            "panel3 f2_mean_lc_ratio out of [0.95, 1.05]",
        ),
        (p3["min_stamp_martin_k8_ratio"] > 0.70, "panel3 Stamp-Martin k=8 collapsed"),
        (p3["lfsr_fp_all_16"] is True, "panel3 lfsr_fp_all_16 failed"),
        (p3["lfsr_f2_all_16"] is True, "panel3 lfsr_f2_all_16 failed"),
        (
            p3["anomalous_curves_total"] == 7 and p3["anomalous_all_lc2"] is True,
            "panel3 anomalous Smart lift control failed",
        ),
        (
            p3["noisy_periodic_all_collapsed"] is True,
            "panel3 noisy_periodic Stamp-Martin control failed",
        ),
        (p3["all_recurrences_verified"] is True, "panel3 recurrence verification failed"),
        (
            p3["total_rho_solves"] == 128 and p3["total_rho_verified"] == 128,
            "panel3 Pollard rho != 128/128",
        ),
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
        and "#print axioms" not in ln
        and "0 sorry" not in ln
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
    if thm_count < 35 or art.get("lean_theorem_count") != thm_count:
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": f"lean theorem count mismatch: {thm_count}",
                }
            )
        )
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 52D verified: 32 curves (28,672 Fp + 65,536 F2 diffs), "
                    f"12/12 Boolean AI curves, 287/287 natural + 96/96 zero-sum L(dO) cells, "
                    f"7/7 anomalous Smart lifts L=2, 128/128 rho solves, "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
