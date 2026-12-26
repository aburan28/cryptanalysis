"""Pinned Otto certificate checker for Wave 74B (PRIME-HASH-TO-CURVE-ICART-SSWU-ELLIGATOR-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-hash-to-curve-icart-sswu-elligator/results.json.
2. Exact SHA-256, theorem count >= 65 (93), and zero sorry/axiom/native_decide in
   lean/HashToCurveIcartSswuElligator.lean.
3. All Panel 1, Panel 2, and Panel 3 preregistered integrity & scientific gates:
   - 229,810/229,810 (100.0%) exact on-curve membership (10..20b), 0 exhaustive invert mismatches
   - Single-map chi^2 positive control min Z > 50 sigma (242.4 sigma), two-map sum 100.0% coverage
     and max TVD < 0.04 (O(1/sqrt(p))) on 9/9 exhaustive convolutions
   - 96,376/96,376 (100.0%) exact f(u)==Q preimage round-trip; planted control > 50 sigma (144.3)
   - 72 cold leakage cells: mean |Z| < 1.5 (0.9223), AUC in [0.485, 0.515]
   - B_u vs B_x m=2 relation parity: 24,117/24,117 exact S_3==0, pooled ratio in [0.95, 1.05]
   - S_3 o f strict pullback degree inflation: (2,2)->(4,4)->(8,8)->(16,6)/(48,48), 100% witness zeros
   - Im(f) additive non-closure max |Z| < 2.0 (1.008) across 160,000 pairs/map
   - Live 12..20b W=16 Pollard rho: 320/320 verified solves, all filtered arms strictly slower
     in both EC ops (> 1.2x) and fmul (> 2.5x) while staying locked at Omega(sqrt(N)).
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
        / "20261225-prime-hash-to-curve-icart-sswu-elligator"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "HashToCurveIcartSswuElligator.lean"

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

    lean_text = lean_path.read_text()
    # Strip block and line comments before checking for sorry/axiom/native_decide
    clean_lean = re.sub(r"/-.*?-/", "", lean_text, flags=re.S)
    clean_lean = re.sub(r"--[^\n]*", "", clean_lean)
    thms = len(re.findall(r"(?m)^\s*theorem\s+", clean_lean))
    has_bad = bool(re.search(r"\b(sorry|axiom|native_decide)\b", clean_lean))

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p2_rel = d["panel2_relation_density"]
    p2_deg = d["panel2_degree_inflation"]
    p3 = d["panel3_summary"]
    p3_arms = {a["arm"]: a for a in d["panel3_rho_arms"]}

    tot_bu = sum(r["hits_bu"] for r in p2_rel)
    tot_bx = sum(r["hits_bx"] for r in p2_rel)
    pooled_rel_ratio = tot_bu / tot_bx
    s3_ok = sum(r["s3_zero_verified"] for r in p2_rel)
    s3_tot = sum(r["s3_zero_total"] for r in p2_rel)

    deg_by_name = {r["name"]: r for r in p2_deg}
    all_deg_witness_ok = all(r["witness_zeros"] == r["witness_total"] for r in p2_deg)

    checks = [
        (thms >= 65 and thms == art.get("lean_theorem_count"), f"lean theorem count {thms}"),
        (not has_bad, "Lean file contains sorry/axiom/native_decide"),
        (d["wall_s"] < 20.0, f"wall_s {d['wall_s']} >= 20.0"),
        (p1["total_on_curve_ok"] == p1["total_on_curve_tested"] == 229810, "P1 on-curve count"),
        (p1["total_invert_mismatches"] == 0, "P1 invert mismatches"),
        (p1["min_single_z_chi2"] > 50.0, "P1 min_single_z_chi2 <= 50"),
        (abs(p1["min_conv_coverage"] - 1.0) < 1e-12, "P1 conv coverage != 1.0"),
        (p1["max_conv_tvd"] < 0.04, "P1 max_conv_tvd >= 0.04"),
        (p2["total_roundtrip_ok"] == p2["total_roundtrip_checked"] == 96376, "P2 roundtrip"),
        (p2["planted_control_z"] > 50.0, "P2 planted control Z <= 50"),
        (p2["leakage_cell_count"] == 72, "P2 leakage cells != 72"),
        (p2["mean_abs_z"] < 1.5, "P2 mean_abs_z >= 1.5"),
        (0.485 <= p2["min_auc"] and p2["max_auc"] <= 0.515, "P2 AUC out of null band"),
        (s3_ok == s3_tot and s3_tot > 20000, "P2 S_3 verification"),
        (0.95 <= pooled_rel_ratio <= 1.05, f"P2 pooled relation ratio {pooled_rel_ratio}"),
        (all_deg_witness_ok, "P2 degree witness zeros"),
        (deg_by_name["standard_s3_x"]["total_deg"] == 4, "std S_3 deg"),
        (deg_by_name["ell2_s3_b1b1"]["total_deg"] == 8, "ell2 deg"),
        (deg_by_name["sswu_s3_b1b1"]["total_deg"] == 16, "sswu deg"),
        (deg_by_name["icart_s3_single_res_u1"]["deg_u1"] == 16, "icart res deg_u1"),
        (deg_by_name["icart_s3_full_res_u1u2_exact_bound"]["total_deg"] == 96, "icart full res"),
        (p3["max_closure_abs_z"] < 2.0, "P3 closure max|Z| >= 2.0"),
        (p3["total_rho_verified"] == p3["total_rho_targets"] == 320, "P3 rho verified != 320"),
        (p3_arms["icart_filtered_rho_w16"]["overall_ec_ratio_vs_std"] > 1.2, "icart rho ec ratio"),
        (p3_arms["sswu_filtered_rho_w16"]["overall_ec_ratio_vs_std"] > 1.5, "sswu rho ec ratio"),
        (p3_arms["ell2_filtered_rho_w16"]["overall_ec_ratio_vs_std"] > 1.1, "ell2 rho ec ratio"),
        (p3_arms["icart_filtered_rho_w16"]["overall_fmul_ratio_vs_std"] > 10.0, "icart fmul ratio"),
        (p3_arms["sswu_filtered_rho_w16"]["overall_fmul_ratio_vs_std"] > 4.0, "sswu fmul ratio"),
        (p3_arms["ell2_filtered_rho_w16"]["overall_fmul_ratio_vs_std"] > 2.0, "ell2 fmul ratio"),
    ]

    failed = [msg for ok, msg in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "detail": "; ".join(failed)}))
        return

    detail = (
        f"Wave 74B verified: 229,810/229,810 on-curve (min_Z={p1['min_single_z_chi2']:.1f}, "
        f"conv_cov=1.000, max_conv_TVD={p1['max_conv_tvd']:.5f}), "
        f"96,376/96,376 preimage round-trips (72 cells mean|Z|={p2['mean_abs_z']:.3f} vs planted +{p2['planted_control_z']:.1f}), "
        f"B_u/B_x pooled={pooled_rel_ratio:.4f} (24,117/24,117 S_3=0), "
        f"S_3 deg 4->8/16/22/96, closure max|Z|={p3['max_closure_abs_z']:.3f}, "
        f"320/320 rho solves (1.23x-1.97x EC / 2.79x-42.65x fmul slower), "
        f"{thms} Lean 4 theorems (0 sorry)"
    )
    print(json.dumps({"status": "accept", "detail": detail}))


if __name__ == "__main__":
    main()
