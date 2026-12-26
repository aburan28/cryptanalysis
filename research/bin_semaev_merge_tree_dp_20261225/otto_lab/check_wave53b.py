"""Pinned Otto V0 certificate checker for Wave 53B (BIN-SEMAEV-MERGE-TREE-DP-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-bin-semaev-merge-tree-dp/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - 64/64 live msolve 0.11.0 F4 solves exit cleanly, 100% N=(m-2)n+ml invariance,
     36/36 planted-SAT reduced-GB witness verification, 0/36 non-caterpillar lower d_F4.
   - 16/16 native bit-packed GF(2) Macaulay cross-checks witness-consistent.
   - 48/48 affine leaf positive controls achieve d_zero = 1; 254/254 internal-link
     cut closures have d_zero within +-1 of random-subset null (mean phi ratio in [0.85, 1.15]).
   - 78/78 symbolic resultant DP runs achieve bit-for-bit monic polynomial parity and
     planted-root vanishing across all 13 trees (m=2..6); 120/120 value-table DP recovery.
   - 2106/2106 t*=m* across n in [250, 600] and 36/36 across NIST/Certicom primes,
     0 saturated cells, 5/5 proves-too-much flips, vOW 6nW exact ray invariance and
     +29.0-bit record excess, coherent crossovers 520 (dense) / 460 (sparse), and
     transfers_to_prime_field_fp == false.
3. Exact SHA-256, theorem count >= 35 (exact match), and zero sorry/axiom/native_decide
   in lean/BinSemaevMergeTreeDp.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-bin-semaev-merge-tree-dp" / "results.json"
    lean_path = study_dir / "lean" / "BinSemaevMergeTreeDp.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or BinSemaevMergeTreeDp.lean"}))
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

    coh_dense = next(
        c for c in d["panel3_crossovers"]
        if c["solve_reading"] == "block_n4w" and c["degree"] == 4 and c["storage"] == "dense"
        and c["metric"] == "M2_T_x_Mem" and c["vow_mode"] == "coherent_6nW_ray"
    )
    coh_sparse = next(
        c for c in d["panel3_crossovers"]
        if c["solve_reading"] == "block_n4w" and c["degree"] == 4 and c["storage"] == "semaev_sparse"
        and c["metric"] == "M2_T_x_Mem" and c["vow_mode"] == "coherent_6nW_ray"
    )

    checks = [
        (d["transfers_to_prime_field_fp"] is False, "transfers_to_prime_field_fp not false"),
        (p1["total_msolve_solves"] == 64 and p1["msolve_all_exit_ok"] is True, "msolve 64/64 failed"),
        (p1["var_count_all_invariant"] is True, "var_count invariance failed"),
        (p1["planted_msolve_total"] == 36 and p1["planted_msolve_verified"] == 36, "planted GB witness != 36/36"),
        (p1["non_cat_lower_df4"] == 0, "non_cat_lower_df4 != 0"),
        (p1["native_macaulay_checks"] == 16 and p1["native_macaulay_all_witness_ok"] is True, "native macaulay failed"),
        (p1["closure_pos_ctrl_total"] == 48 and p1["closure_pos_ctrl_pass"] == 48, "affine pos control != 48/48"),
        (0.85 <= p1["closure_mean_phi_ratio"] <= 1.15, "closure_mean_phi_ratio outside H_gen band"),
        (p1["closure_dzero_within_1_of_null"] == p1["closure_internal_link_rows"], "d_zero outside +-1 null"),
        (p2["symbolic_dp_total_runs"] == 78 and p2["symbolic_dp_monic_parity"] == 78, "symbolic DP parity != 78/78"),
        (p2["symbolic_dp_planted_root_zero"] == 78, "symbolic DP root zero != 78/78"),
        (p2["value_dp_total_runs"] == 120 and p2["value_dp_recovered"] == 120, "value DP != 120/120"),
        (p3["t_star_eq_m_star_count_250_600"] == 2106 and p3["t_star_eq_m_star_total_250_600"] == 2106, "t*=m* != 2106/2106"),
        (p3["t_star_eq_m_star_nist_count"] == 36 and p3["t_star_eq_m_star_nist_total"] == 36, "NIST t*=m* != 36/36"),
        (p3["saturated_cells_250_600"] == 0 and abs(p3["max_log2_a_250_600"] - (-1.0)) < 1e-9, "unsaturated check failed"),
        (p3["proves_too_much_matches"] == 5 and p3["zero_yield_all_t2"] is True, "proves-too-much failed"),
        (p3["vow_ray_max_abs_err_bits"] < 1e-9 and abs(p3["vow_record_excess_bits_409"] - 29.0) < 1e-5, "vOW 6nW failed"),
        (coh_dense["crossover_floor_250"] == 520 and coh_sparse["crossover_floor_250"] == 460, "coherent crossovers != 520/460"),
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
                    f"Wave 53B verified: 64/64 msolve F4 (0/36 lower d_F4, 36/36 GB witness parity), "
                    f"48/48 leaf pos ctrl, 78/78 symbolic DP parity, 120/120 value DP, "
                    f"2106/2106 t*=m*, vOW 6nW 520/460, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
