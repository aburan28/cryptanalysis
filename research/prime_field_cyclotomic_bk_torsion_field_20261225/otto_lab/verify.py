#!/usr/bin/env python3
"""Otto V0 evaluator for EXP-PCYC-001 (PRIME-CYCLOTOMIC-GAUSSIAN-PERIODS-BALASUBRAMANIAN-KOBLITZ-EC-20261225)."""
import hashlib
import json
import pathlib
import re
import sys


def sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    raw_in = sys.stdin.read().strip()
    if not raw_in:
        print(json.dumps({"status": "reject", "score": 0, "detail": "empty stdin"}))
        return 1
    req = json.loads(raw_in)
    claim = req.get("artifact", req)
    lab_dir = pathlib.Path(__file__).resolve().parent

    meas_path = lab_dir / claim["measurements_file"]
    lean_path = lab_dir / claim["lean_file"]
    if not meas_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "score": 0, "detail": "missing pinned artifact"}))
        return 1

    if sha256(meas_path) != claim["measurements_sha256"]:
        print(json.dumps({"status": "reject", "score": 0, "detail": "measurements sha256 mismatch"}))
        return 1
    if sha256(lean_path) != claim["lean_sha256"]:
        print(json.dumps({"status": "reject", "score": 0, "detail": "lean sha256 mismatch"}))
        return 1

    data = json.loads(meas_path.read_text())
    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    sorry_count = len(re.findall(r"\bsorry\b", lean_text))

    p1a = data["panel1a_gaussian_periods"]
    p1b = data["panel1b_norm_descent_and_fp_ic"]
    p2 = data["panel2_bk_small_k_control"]
    p34 = data["panel3_and_4_cold_ec"]

    checks = [
        (p1a["num_primes"] == 20, "p1a num_primes != 20"),
        (p1a["quad_trace_passed"] == p1a["quad_checks"] == 100, "p1a quad trace != 100/100"),
        (p1a["quad_minpoly_passed"] == 100, "p1a quad minpoly != 100/100"),
        (p1a["quad_rationality_passed"] == 100, "p1a quad rationality != 100/100"),
        (p1a["cubic_trace_passed"] == p1a["cubic_checks"] == 60, "p1a cubic trace != 60/60"),
        (p1a["cubic_minpoly_passed"] == 60, "p1a cubic minpoly != 60/60"),
        (p1a["cubic_rationality_passed"] == 60, "p1a cubic rationality != 60/60"),
        (p1b["fp6_fields"] == 20 and p1b["fp6_pairs_total"] == 2000, "p1b fp6 counts mismatch"),
        (p1b["fp6_n2_landing_passed"] == 2000 and p1b["fp6_n3_landing_passed"] == 2000, "p1b landing != 2000"),
        (p1b["fp6_n2_hom_passed"] == 2000 and p1b["fp6_n3_hom_passed"] == 2000, "p1b hom != 2000"),
        (p1b["fp6_crt_solves_passed"] == 20, "p1b crt solves != 20"),
        (p1b["fp_ic_solves_passed"] == p1b["fp_ic_total"] == 20, "p1b fp_ic solves != 20"),
        (p1b["fp_ic_ols"]["slope"] < 0.35, "p1b fp_ic OLS slope >= 0.35"),
        (p2["total_curves"] == 16 and p2["k2_passed"] == 8 and p2["k3_passed"] == 8 and p2["all_passed"] == 16, "p2 BK control != 16/16"),
        (p34["num_curves"] == 28 and p34["gcd_eq_1_count"] == 28, "p3 gcd(N,p-1)=1 != 28/28"),
        (p34["k_le_32_count"] == 0 and p34["min_k"] > 32, "p3 small k detected"),
        (0.25 <= p34["median_k_over_N"] <= 0.75, "p3 median k/N outside [0.25, 0.75]"),
        (p34["ols_k_vs_N"]["slope"] >= 0.80, "p3 k OLS slope < 0.80"),
        (p34["ols_elem_bits_vs_N"]["slope"] >= 0.85, "p3 elem_bits OLS slope < 0.85"),
        (p34["norm_trivial_targets_passed"] == p34["targets_total"] == 28000, "p3 norm triviality != 28000/28000"),
        (p34["norm_trivial_evals_passed"] == p34["norm_trivial_evals_total"] == 112000, "p3 norm evals != 112000/112000"),
        (abs(p34["auc_lsb"] - 0.5) < 0.02 and abs(p34["auc_msb"] - 0.5) < 0.02, "p3 AUC deviated from 0.50"),
        (p34["mi_bc_bits"] < 0.005, "p3 MI_bc >= 0.005 bits"),
        (p34["cyclotomic_pairs_total"] == 336 and p34["cyclotomic_div_hits_total"] == 0, "p3 Phi_d div != 0/336"),
        (p34["rho_solves_verified"] == p34["rho_targets_total"] == 112, "p4 rho solves != 112/112"),
        (0.40 <= p34["ols_rho_steps"]["slope"] <= 0.60, "p4 rho OLS outside [0.40, 0.60]"),
        (p34["bk_floor_loses_to_rho_count"] == 28, "p4 bk floor did not lose on 28/28"),
        (p34["gaussian_period_probe_solves"] == 0, "p4 gaussian period probe solved > 0"),
        (data["falsifier_triggered"] is False, "falsifier triggered"),
        (data["transfers_to_prime_field_fp"] is False, "transfers_to_prime_field_fp != false"),
        (data["total_wall_ms"] < 20000, "total_wall_ms >= 20000"),
        (thm_count == claim["lean_theorems"] and thm_count >= 120, "lean theorem count < 120 or mismatch"),
        (sorry_count == 0, "lean file contains sorry"),
    ]

    failed = [msg for ok, msg in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "score": 0, "detail": "; ".join(failed)}))
        return 1

    detail = (
        f"P1A: quad=100/100 cubic=60/60; "
        f"P1B: fp6_hom=2000/2000 crt=20/20 ic=20/20 (OLS {p1b['fp_ic_ols']['slope']:.4f}); "
        f"P2: BK=16/16 (8 k=2 + 8 k=3 MNT); "
        f"P3: gcd1=28/28 k<=32=0 med_k/N={p34['median_k_over_N']:.4f} k_OLS={p34['ols_k_vs_N']['slope']:.4f} "
        f"norm_triv=28000/28000 phi_div=0/336 AUC=({p34['auc_lsb']:.4f},{p34['auc_msb']:.4f}) MI_bc={p34['mi_bc_bits']:.5f}b; "
        f"P4: rho=112/112 (OLS {p34['ols_rho_steps']['slope']:.4f}) bk_loses=28/28 (18b={p34['bk_floor_ratio_18b_elem_bits_vs_rho_steps']:.1f}x) probe=0/28; "
        f"wall={data['total_wall_ms']}ms; lean={thm_count} thms (0 sorry)"
    )
    print(json.dumps({"status": "accept", "score": 2500, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
