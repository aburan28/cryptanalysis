"""Pinned Otto certificate checker for Wave 51C (BIN-COFACTOR-PROJECTION-M3-AUDIT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-bin-cofactor-proj-m3/results.json.
2. All preregistered Panel 1 & Panel 2 integrity gates:
   - 9 curves, 25 rungs (14 m=2 + 11 m=3), 1500/1500 verified IC solves,
     1440/1440 verified matched negation Pollard rho walks.
   - Prime-order h=1 fp24 negative control bit-identical across Arms A, B, C
     (exact 1.0000x, transfers_to_prime_field_fp == False).
   - Both m=2 and m=3 pooled per-probe yield(B)/yield(A) inside [0.7*h_eff, 1.3*h_eff].
   - Arm B beats Arm C on every h >= 4 row and stays strictly above matched rho.
   - All 13 prime degrees have 0 nontrivial 2-torsion-invariant subspaces;
     composite positive controls {12, 16, 20} match exact counts [4, 3, 4].
   - All 11 standardized binary curves satisfy gcd(h, r) = 1 with <= 2-bit cofactor
     entropy on E and 0 bits on <G>.
   - All 10 HOLD-O curves across n in {15, 17, 19, 21, 23} collapse 100% of T_2
     translations under [h]P and add 0 subgroup relations beyond [h]P projection.
3. Exact SHA-256, theorem count >= 32, and zero sorry/axiom/native_decide in
   lean/BinCofactorProjectionM3.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-bin-cofactor-proj-m3" / "results.json"
    lean_path = study_dir / "lean" / "BinCofactorProjectionM3.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or BinCofactorProjectionM3.lean"}))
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
        (d.get("transfers_to_prime_field_fp") is False, "transfers_to_prime_field_fp must be False"),
        (p1["total_curves"] == 9, "panel1 total_curves != 9"),
        (p1["total_rungs"] == 25 and p1["m2_rungs"] == 14 and p1["m3_rungs"] == 11, "rung counts mismatch"),
        (p1["total_ic_solves"] == 1500 and p1["total_ic_verified"] == 1500, "ic solves != 1500/1500"),
        (p1["total_rho_walks"] == 1440 and p1["total_rho_verified"] == 1440, "rho walks != 1440/1440"),
        (p1["fp24_bit_identical_all_arities"] is True, "fp24 not bit-identical"),
        (p1["min_gap_b_over_rho"] > 1.0, "Arm B fell below rho"),
        (p1["m2_yield_all_in_07_13_heff"] is True, "m2 yield outside [0.7, 1.3]*h_eff"),
        (p1["m3_yield_all_in_07_13_heff"] is True, "m3 yield outside [0.7, 1.3]*h_eff"),
        (p1["arm_b_beats_arm_c_all_h_ge_4"] is True, "Arm B did not beat Arm C on all h >= 4"),
        (p2["prime_degrees_audited"] == 13, "prime_degrees_audited != 13"),
        (p2["all_prime_degrees_zero_nontrivial_subspaces"] is True, "prime degree subspace check failed"),
        (p2["composite_control_subspace_counts"] == [4, 3, 4], "composite control counts != [4, 3, 4]"),
        (p2["std_binary_curves_audited"] == 11, "std_binary_curves_audited != 11"),
        (p2["std_all_coprime_and_le_2bit_cap"] is True, "std binary curve Sylow check failed"),
        (p2["hold_o_curves_audited"] == 10, "hold_o_curves_audited != 10"),
        (p2["hold_o_total_extra_subgroup_relations"] == 0, "HOLD-O extra subgroup relations != 0"),
        (p2["hold_o_all_t2_collapsed_under_hP"] is True, "HOLD-O T_2 collapse failed"),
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
        if not ln.strip().startswith("--") and "zero `sorry`" not in ln and "0 sorry" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 32 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 51C verified: 9 curves (25 rungs: 14 m=2 + 11 m=3), "
                    f"1500/1500 IC + 1440/1440 rho solves, fp24 exact 1.0000x, "
                    f"13 prime degrees empty vs [4,3,4] composite, 11 std curves gcd(h,r)=1, "
                    f"10 HOLD-O curves 0 extra rels, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
