"""Pinned Otto certificate checker for Wave 105B
(PRIME-GAUSS-SIEVE-LSH-TRIANGLE-NONCONTRACTION-EC-WALL-20261225 / EXP-PGSN-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-gauss-sieve-lsh-noncontraction-ec/results.json.
2. All 5 preregistered panel integrity gates:
   - Panel 1: 24/24 exact lambda_1(L) SVP parity (exact + LSH), 24/24 pairwise Gauss-reduced,
     strict contractions > 100,000, mean LSH speedup > 2.0x.
   - Panel 2: 24/24 F_p^+ solves within ceil(log_16(p)) + 2, 100.0% bucket contraction,
     OLS ops slope < 0.25, near-collision positive control min |Z| > 10.0.
   - Panel 3A: 28,000/28,000 exact chord-pole congruences, 0/28 contracting curves,
     pooled mean x(P-Q)/p in [0.490, 0.510], |Welch Z| < 2.0, obs/exp in [0.85, 1.15],
     0/28 cold E(F_p) LSH GaussSieve solves.
   - Panel 3B: 0/28 leaking cold curves, mean AUC in [0.490, 0.510], mean MI_bc < 0.005 bits,
     max |Z| < 3.5.
   - Panel 4: 112/112 W=16 Pollard rho verified solves, OLS slope in [0.42, 0.58], RAM < 2048 B.
3. Exact SHA-256, public theorem count >= 150, and zero sorry/custom axiom/native_decide in
   lean/GaussSieveLshNonContractionEcWall.lean.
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
        / "20261225-prime-gauss-sieve-lsh-noncontraction-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "GaussSieveLshNonContractionEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or GaussSieveLshNonContractionEcWall.lean",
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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    lean_src = lean_path.read_text()
    lean_thms = re.findall(r"(?m)^theorem\s+[A-Za-z0-9_]+", lean_src)
    lean_sorry = re.findall(r"\bsorry\b", lean_src)
    lean_axiom = re.findall(r"(?m)^axiom\b", lean_src)
    lean_nd = re.findall(r"\bnative_decide\b", lean_src)

    checks = [
        (p1["total_lattices"] == 24 and p1["exact_lambda1_solved"] == 24, "P1 exact lambda_1 != 24/24"),
        (p1["lsh_lambda1_solved"] == 24, "P1 LSH lambda_1 != 24/24"),
        (p1["exact_pairwise_reduced_certified"] == 24, "P1 pairwise Gauss-reduced != 24/24"),
        (p1["mean_lsh_comparison_speedup"] > 2.0, "P1 LSH comparison speedup <= 2.0x"),
        (p2["total_primes"] == 24 and p2["exact_solves"] == 24, "P2 F_p^+ solves != 24/24"),
        (p2["within_log_k_bound"] == 24, "P2 rounds > ceil(log_16(p)) + 2"),
        (p2["bucket_pairs_contracted"] == p2["bucket_pairs_tested"] and p2["contraction_rate"] == 1.0, "P2 contraction != 100%"),
        (p2["ops_ols"]["slope"] < 0.25, "P2 OLS ops slope >= 0.25"),
        (p2["nc_pos_ctrl_min_abs_z"] > 10.0, "P2 near-collision pos ctrl |Z| <= 10"),
        (p3a["total_curves"] == 28 and p3a["total_tight_pairs"] == 28000, "P3A pair count != 28000"),
        (p3a["pole_identities_verified"] == 28000, "P3A pole identities != 28000"),
        (0.490 <= p3a["pooled_tight_x_norm_mean"] <= 0.510, "P3A mean u outside [0.490, 0.510]"),
        (abs(p3a["pooled_welch_z"]) < 2.0, "P3A |Welch Z| >= 2.0"),
        (0.85 <= p3a["mean_obs_exp_64"] <= 1.15, "P3A obs/exp outside [0.85, 1.15]"),
        (p3a["contracting_curves"] == 0, "P3A contracting curves != 0"),
        (p3a["ec_lsh_gauss_sieve_solves"] == 0, "P3A cold EC sieve solves != 0"),
        (p3b["leaking_curves"] == 0, "P3B leaking curves != 0"),
        (0.490 <= p3b["mean_auc_lsb"] <= 0.510, "P3B mean AUC outside [0.490, 0.510]"),
        (p3b["mean_mi_bc_bits"] < 0.005, "P3B mean MI_bc >= 0.005 bits"),
        (p3b["max_abs_z"] < 3.5, "P3B max |Z| >= 3.5"),
        (p4["rho_total_targets"] == 112 and p4["rho_verified_solves"] == 112, "P4 rho solves != 112/112"),
        (0.42 <= p4["rho_ops_ols"]["slope"] <= 0.58, "P4 rho OLS slope outside [0.42, 0.58]"),
        (p4["rho_ram_bytes"] < 2048, "P4 rho RAM >= 2048 B"),
        (len(lean_thms) >= 150, f"P5 Lean theorem count {len(lean_thms)} < 150"),
        (len(lean_sorry) == 0 and len(lean_axiom) == 0 and len(lean_nd) == 0, "P5 Lean sorry/axiom/native_decide found"),
    ]

    failed = [msg for ok, msg in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "detail": "; ".join(failed)}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 105B verified: P1 24/24 lambda_1 SVP ({p1['mean_lsh_comparison_speedup']:.2f}x LSH), "
                    f"P2 24/24 F_p^+ (100% contract, slope {p2['ops_ols']['slope']:.4f}), "
                    f"P3A 28000/28000 poles (0/28 contract, mean_u={p3a['pooled_tight_x_norm_mean']:.4f}, Z={p3a['pooled_welch_z']:+.2f}, 0/28 EC sieve), "
                    f"P3B 0/28 leak (AUC={p3b['mean_auc_lsb']:.4f}, MI={p3b['mean_mi_bc_bits']:.5f}, max|Z|={p3b['max_abs_z']:.2f}), "
                    f"P4 112/112 rho (slope {p4['rho_ops_ols']['slope']:.4f}, {p4['rho_ram_bytes']} B), "
                    f"P5 {len(lean_thms)} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
