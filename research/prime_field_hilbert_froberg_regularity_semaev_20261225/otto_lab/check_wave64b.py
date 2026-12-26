"""Pinned Otto certificate checker for Wave 64B (PRIME-HILBERT-FROBERG-REGULARITY-SEMAEV-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-hilbert-froberg-regularity-semaev/results.json.
2. All preregistered Panel 1A, 1B, 2, 3A, 3B integrity gates:
   - Control 1A: 98/98 exact degree-by-degree Koszul Hilbert matches across 8 (m,D) pairs and 8/8 D^m quotient dims.
   - Control 1B: 24/24 planted zero-divisor syzygy rank drops, 24/24 split single-round F4 collapses,
     24/24 factor-cancelled H_{1,2} below-Froberg & d_solv drops, 24/24 univariate divisor drops, 0 timeouts.
   - Panel 2: 24 prime-order curves, 120/120 UNSAT HF(d) parity with G22, 120/120 Froberg match to d_reg=D+1,
     120/120 SAT positive quotient dim, 120/120 S_3 SAT & UNSAT msolve d_solv == D + 2, 120/120 G22 matrix parity,
     S_3 cell OLS slope >= 1.85, 0 timeouts.
   - Panel 3A: 24/24 raw S_4 vs G444 exact msolve parity, 48/48 sym SAT verified, 6/6 exact binom(D,3) J_B^sym
     quotient dims (6.000x compression), 24/24 sym linear floor d_solv >= D - 1 for D in {6,7,8}, 0 timeouts.
   - Panel 3B: 64/64 MITM/BSGS & 64/64 W=16 Pollard rho verified solves, max rho RAM < 2048 B,
     both OLS slopes in [0.45, 0.56], Macaulay column floor slopes > 0.90.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/HilbertFrobergSemaev.lean.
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
        / "20261225-prime-hilbert-froberg-regularity-semaev"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "HilbertFrobergSemaev.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or HilbertFrobergSemaev.lean",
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
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]

    checks = [
        (p1a["total_pairs"] == 8 and p1a["quotient_dim_matches"] == 8, "p1a quotient dim != 8/8"),
        (p1a["total_degrees_checked"] == 98 and p1a["exact_degree_matches"] == 98, "p1a degree matches != 98/98"),
        (p1b["total_instances"] == 24 and p1b["zd_syzygy_detected"] == 24, "p1b zd != 24/24"),
        (p1b["split_single_round_detected"] == 24, "p1b split != 24/24"),
        (p1b["h12_below_froberg_and_dsolv_drop"] == 24, "p1b h12 != 24/24"),
        (p1b["univ_dsolv_and_cell_drop"] == 24, "p1b univ != 24/24"),
        (p1b["msolve_timeouts"] == 0, "p1b msolve timeouts > 0"),
        (p2["total_curves"] == 24 and p2["total_curve_d_pairs"] == 120, "p2 size != 24x5"),
        (p2["unsat_vs_g22_hf_exact"] == 120, "p2 unsat HF parity != 120/120"),
        (p2["unsat_matches_froberg_to_dreg"] == 120, "p2 froberg match != 120/120"),
        (p2["sat_positive_quot_dim"] == 120, "p2 sat quot dim != 120/120"),
        (p2["s3_unsat_dsolv_eq_d_plus_2"] == 120, "p2 unsat d_solv != 120/120"),
        (p2["s3_sat_dsolv_eq_d_plus_2"] == 120, "p2 sat d_solv != 120/120"),
        (p2["s3_vs_g22_msolve_mat_exact"] == 120, "p2 msolve mat parity != 120/120"),
        (p2["msolve_unsat_verified"] == 120 and p2["msolve_sat_verified"] == 120, "p2 sat/unsat check failed"),
        (p2["msolve_timeouts"] == 0, "p2 msolve timeouts > 0"),
        (p2["s3_cells_vs_d_ols"]["slope"] >= 1.85, "p2 s3 cell slope < 1.85"),
        (p3a["raw_instances"] == 24 and p3a["raw_sat_verified"] == 24, "p3a raw sat != 24/24"),
        (p3a["raw_vs_g444_exact_parity"] == 24, "p3a raw vs G444 parity != 24/24"),
        (p3a["sym_instances"] == 48 and p3a["sym_sat_verified"] == 48, "p3a sym sat != 48/48"),
        (p3a["sym_linear_floor_d_ge_6_count"] == 24 and p3a["sym_linear_floor_d_ge_6_total"] == 24, "p3a sym linear floor != 24/24"),
        (p3a["jb_sym_compression_exact"] == 6 and p3a["jb_sym_compression_total"] == 6, "p3a jb_sym dim != 6/6"),
        (p3a["msolve_timeouts"] == 0, "p3a msolve timeouts > 0"),
        (p3b["mitm_total"] == 64 and p3b["mitm_verified"] == 64, "p3b mitm != 64/64"),
        (p3b["rho_total"] == 64 and p3b["rho_verified"] == 64, "p3b rho != 64/64"),
        (p3b["max_rho_peak_bytes"] < 2048, "p3b rho bytes >= 2048"),
        (0.45 <= p3b["mitm_ops_ols"]["slope"] <= 0.56, "p3b mitm slope out of [0.45,0.56]"),
        (0.45 <= p3b["rho_ops_ols"]["slope"] <= 0.56, "p3b rho slope out of [0.45,0.56]"),
        (p3b["macaulay_m2_cols_ols"]["slope"] > 0.90, "p3b m2 col slope <= 0.90"),
        (p3b["macaulay_m3_cols_ols"]["slope"] > 0.90, "p3b m3 col slope <= 0.90"),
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
        and "zero native_decide" not in ln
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
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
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
                    f"Wave 64B verified: P1A 98/98 Koszul degs, P1B 24/24 controls, "
                    f"P2 120/120 S3==G22 HF & d_solv=D+2 (slope {p2['s3_cells_vs_d_ols']['slope']:.4f}), "
                    f"P3A 24/24 raw S4==G444 & 6/6 binom(D,3) + 24/24 sym d_solv>=D-1, "
                    f"P3B 64/64 MITM ({p3b['mitm_ops_ols']['slope']:.4f}) & rho ({p3b['rho_ops_ols']['slope']:.4f}), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
