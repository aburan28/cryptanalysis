"""Pinned Otto certificate checker for Wave 100B
(PRIME-POST-QUANTUM-GOPPA-ALTERNANT-SYNDROME-EC-WALL-20261225, EXP-PGOP-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-goppa-alternant-syndrome-ec-wall/results.json.
2. All preregistered Panel 1, Panel 2, Panel 3A/3B, and Panel 4 invariants:
   - Panel 1: 24 primes, 96/96 exact RS/Alternant recovery, 96/96 key-eq ok,
     |OLS_p| <= 0.05, min_speedup_t8 >= 10000
   - Panel 2: 24 curves, 24/24 full rank H_AG, 48/48 exact elliptic AG recovery,
     |OLS_p| <= 0.05, 0 dlog leaks
   - Panel 3A/3B: 28 cold curves, 28,000 targets, 28/28 gcd(N,p)=1, 28/28 affine ker=0,
     0/28 F_p-linear syndrome fit, 28/28 zero-redundancy, nonlin_rate > 0.9995,
     84,000 Sugiyama runs, 28/28 degree saturated, 0 low-weight collapses,
     0 Chien full splits, max|Z| < 3.5, 0/28 cold solves
   - Panel 4: 112/112 verified W=16 Pollard rho solves, OLS in [0.42, 0.58]
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/GoppaAlternantSyndromeEcWall.lean.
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
        / "20261225-prime-goppa-alternant-syndrome-ec-wall"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "GoppaAlternantSyndromeEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or GoppaAlternantSyndromeEcWall.lean",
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

    checks = [
        (p1["primes"] == 24, "panel1 primes != 24"),
        (p1["total_instances"] == 96 and p1["recovered_count"] == 96, "panel1 recovery != 96/96"),
        (p1["key_eq_ok_count"] == 96, "panel1 key_eq != 96"),
        (abs(p1["ols_ops_vs_log2p"]) <= 0.05, "panel1 ols_ops_vs_log2p out of [-0.05, 0.05]"),
        (p1["min_speedup_t8"] >= 10000.0, "panel1 min_speedup_t8 < 10000"),
        (p2["curves"] == 24 and p2["full_rank_count"] == 24, "panel2 full_rank != 24/24"),
        (p2["total_instances"] == 48 and p2["recovered_count"] == 48, "panel2 recovery != 48/48"),
        (abs(p2["ols_ops_vs_log2p"]) <= 0.05, "panel2 ols_ops_vs_log2p out of [-0.05, 0.05]"),
        (p2["dlog_leaks"] == 0, "panel2 dlog_leaks != 0"),
        (p3["curves"] == 28 and p3["total_targets"] == 28000, "panel3 targets != 28000"),
        (p3["curves_gcd_one"] == 28, "panel3 gcd_one != 28"),
        (p3["curves_affine_kernel_zero"] == 28, "panel3 affine_kernel_zero != 28"),
        (p3["curves_linear_syndrome_ok"] == 0, "panel3 linear_syndrome_ok != 0"),
        (p3["curves_zero_redundancy"] == 28, "panel3 zero_redundancy != 28"),
        (p3["nonlin_rate"] > 0.9995 and p3["nonlin_xy_rate"] == 1.0, "panel3 nonlin_rate check failed"),
        (p3["total_sugiyama_runs"] == 84000, "panel3 sugiyama_runs != 84000"),
        (p3["curves_deg_saturated"] == 28, "panel3 deg_saturated != 28"),
        (p3["total_low_weight_collapses"] == 0, "panel3 low_weight_collapses != 0"),
        (p3["total_chien_full_splits_t8"] == 0, "panel3 chien_full_splits_t8 != 0"),
        (p3["max_abs_z"] < 3.5, "panel3 max_abs_z >= 3.5"),
        (p3["curves_solved_cold"] == 0 and p3["total_cold_solves"] == 0, "panel3 cold_solves != 0"),
        (p4["total_targets"] == 112 and p4["verified_solves"] == 112, "panel4 rho != 112/112"),
        (0.42 <= p4["ols_rho_steps_vs_log2n"] <= 0.58, "panel4 rho OLS out of [0.42, 0.58]"),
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
        and not ln.strip().startswith("/-")
        and "0 sorry" not in ln
        and "no custom `axiom`" not in ln
        and "no `native_decide`" not in ln
        and "without `native_decide`" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 100B verified: P1 RS/Alt {p1['recovered_count']}/96 (OLS_p={p1['ols_ops_vs_log2p']:.4f}, "
                    f"sp8={p1['min_speedup_t8']:.1f}x), P2 AG {p2['recovered_count']}/48 (rank 24/24), "
                    f"P3A nonlin={p3['nonlin_rate']*100:.4f}% (xy 100.0%, lin=0/28, t_uniq=0), "
                    f"P3B sat8={p3['mean_sat_rate_t8']*100:.4f}% (0 collapses, max|Z|={p3['max_abs_z']:.3f}, "
                    f"0/28 cold solves), P4 Rho 112/112 (OLS={p4['ols_rho_steps_vs_log2n']:.4f}), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
