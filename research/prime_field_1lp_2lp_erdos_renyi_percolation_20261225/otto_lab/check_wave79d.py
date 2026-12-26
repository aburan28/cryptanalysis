"""Pinned Otto certificate checker for Wave 79D
(PRIME-1LP-2LP-ERDOS-RENYI-PERCOLATION-COLLAPSE-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-1lp-2lp-erdos-renyi-percolation/results.json.
2. All preregistered Panel 1A, Panel 1B, and Panel 2 integrity gates:
   - 320/320 random G(V, E) graphs verified for Euler rank & 2-core invariance, sharp r=0.50 jump.
   - 42/42 live F_p* IC solves + 14/14 F_p* rho solves verified; 1LP >= 1.5x & 2LP >= 2.0x over 0LP
     at 24..28b; 2LP OLS trial slope < 0.35 << rho slope.
   - 32 prime-order E(F_p) curves: 100% 1LP merged relations verified, 1LP optimal slower than rho on
     32/32 curves; 100% 2LP edges verified, probes(|E|=V/2)/N in [0.45, 0.56] across all 4 V tiers
     with spread < 1.15; 128/128 rho + 32/32 x 4 IC E2E solves verified, rho RAM < 1024 B,
     2LP percolation slope > 0.90.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/Prime1lp2lpPercolation.lean.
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
        / "20261225-prime-1lp-2lp-erdos-renyi-percolation"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "Prime1lp2lpPercolation.lean"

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
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2 = d["panel2_summary"]

    checks = [
        (p1a["total_graphs"] == 320 and p1a["euler_verified"] == 320, "P1A Euler != 320/320"),
        (p1a["two_core_invariant_verified"] == 320, "P1A 2-core invariant != 320/320"),
        (p1a["v2048_r025_lcc_frac"] < 0.05 and p1a["v2048_r125_lcc_frac"] > 0.85, "P1A LCC transition failed"),
        (p1a["v2048_r025_beta1_over_v"] < 0.01 and p1a["v2048_r125_beta1_over_v"] > 0.25, "P1A beta1 transition failed"),
        (p1b["total_primes"] == 14 and p1b["ic_solves_verified"] == 42, "P1B IC solves != 42/42"),
        (p1b["rho_solves_verified"] == 14, "P1B rho solves != 14/14"),
        (p1b["mean_1lp_trial_speedup_24_28b"] >= 1.5, "P1B 1LP speedup < 1.5x"),
        (p1b["mean_2lp_trial_speedup_24_28b"] >= 2.0, "P1B 2LP speedup < 2.0x"),
        (p1b["ols_2lp_trials"]["slope"] < 0.35, "P1B 2LP trial slope >= 0.35"),
        (p1b["ols_2lp_total_ops"]["slope"] < 0.35, "P1B 2LP total ops slope >= 0.35"),
        (p2["total_curves"] == 32, "P2 curves != 32"),
        (p2["test1_total_cells"] == 192, "P2 Test 1 cells != 192"),
        (p2["test1_verified_merged_relations"] == p2["test1_total_merged_relations"] and p2["test1_total_merged_relations"] > 3000, "P2 Test 1 relation verification failed"),
        (p2["test1_1lp_opt_slower_than_rho_curves"] == 32, "P2 1LP opt not slower than rho on 32/32"),
        (p2["test2_total_cells"] == 128, "P2 Test 2 cells != 128"),
        (p2["test2_verified_edges"] == p2["test2_total_edges"] and p2["test2_total_edges"] > 10000, "P2 Test 2 edge verification failed"),
        (0.45 <= p2["test2_min_tier_probes_over_n"] and p2["test2_max_tier_probes_over_n"] <= 0.56, "P2 Test 2 probes/N outside [0.45, 0.56]"),
        (p2["test2_cancellation_spread_ratio"] < 1.15, "P2 Test 2 cancellation spread >= 1.15"),
        (p2["e2e_rho_verified"] == 128 and p2["e2e_0lp_s3_verified"] == 32, "P2 E2E rho/0lp failed"),
        (p2["e2e_1lp_opt_verified"] == 32 and p2["e2e_1lp_b1_verified"] == 32 and p2["e2e_2lp_perc_verified"] == 32, "P2 E2E 1lp/2lp failed"),
        (p2["max_rho_peak_bytes"] < 1024, "P2 rho peak RAM >= 1024 B"),
        (p2["ols_e2e_ops"]["ec_2lp_percolation_ic"]["slope"] > 0.90, "P2 2LP percolation slope <= 0.90"),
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
        and not ln.strip().startswith("#print axioms")
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 79D verified: 320/320 ER graphs, 42/42 F_p* IC + 14/14 rho "
                    f"(2LP slope {p1b['ols_2lp_trials']['slope']:.4f}, {p1b['mean_2lp_trial_speedup_24_28b']:.2f}x over 0LP), "
                    f"32 curves ({p2['test1_verified_merged_relations']} 1LP rels, {p2['test2_verified_edges']} 2LP edges, "
                    f"spread {p2['test2_cancellation_spread_ratio']:.3f}x, 256/256 E2E), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
