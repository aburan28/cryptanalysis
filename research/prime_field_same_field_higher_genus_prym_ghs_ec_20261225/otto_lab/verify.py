#!/usr/bin/env python3
"""Otto V0 evaluator for EXP-PGHS-001 (Same-Field Higher-Genus / Prym Covers Over F_p vs GHS Wall)."""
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

    p1 = data["panel1_bielliptic_pullback"]
    p2 = data["panel2_small_q_genus3_gt"]
    p3a = data["panel3a_pullback_smoothness"]
    p3b = data["panel3b_n1_and_inversion"]
    p4 = data["panel4_e2e_benchmarks"]

    checks = [
        (p1["curves_tested"] == 24, "P1 curves != 24"),
        (p1["homomorphism_pass"] == 2400 and p1["homomorphism_total"] == 2400, "P1 hom != 2400/2400"),
        (p1["associativity_pass"] == 2400 and p1["associativity_total"] == 2400, "P1 assoc != 2400/2400"),
        (p2["curves_tested"] == 12 and p2["gt_verified"] == 12 and p2["rho_verified"] == 12, "P2 verify != 12/12"),
        (p2["ols_gt_gae_vs_log2_jac"]["slope"] < 0.44, "P2 GT OLS >= 0.44"),
        (p2["gt_beats_rho_upper_count"] == p2["upper_rung_count"] == 5, "P2 GT did not win all 5/5 upper rungs"),
        (p3a["cold_curves"] == 28 and p3a["total_pullback_probes"] == 28000, "P3A probes != 28000"),
        (0.48 <= p3a["overall_split_rate"] <= 0.52, "P3A split rate out of [0.48, 0.52]"),
        (0.85 <= p3a["overall_ratio_sqrt"] <= 1.15, "P3A ratio_sqrt out of [0.85, 1.15]"),
        (p3a["anomalous_curves"] == 0, "P3A anomalous curves != 0"),
        (p3b["n1_certified_curves"] == 28 and p3b["total_proper_subfields"] == 0, "P3B n=1 certification failed"),
        (p4["native_rho_verified"] == 112 and p4["native_rho_total"] == 112, "P4 native rho != 112/112"),
        (p4["pullback_rho_verified"] == 112 and p4["pullback_rho_total"] == 112, "P4 pullback rho != 112/112"),
        (p4["same_field_ic_verified"] == 28 and p4["same_field_ic_total"] == 28, "P4 same_field_ic != 28/28"),
        (p4["ic_loses_to_rho_curves"] == 28, "P4 IC did not lose on 28/28 curves"),
        (p4["ols_same_field_ic_ops"]["slope"] >= 0.95, "P4 same_field_ic OLS < 0.95"),
        (p4["rung18_ic_vs_rho_ops"] >= 100.0, "P4 18b IC vs rho ops < 100x"),
        (p4["rung18_pullback_rho_vs_native_fmuls"] >= 5.0, "P4 pullback rho fmul overhead < 5x"),
        (data["falsifier_triggered"] is False, "falsifier triggered"),
        (data["transfers_to_prime_field_fp"] is False, "transfers_to_prime_field_fp != false"),
        (data["total_wall_ms"] < 20000.0, "wall_ms >= 20000"),
        (thm_count == claim["lean_theorems"] and thm_count >= 150, "lean theorem count mismatch"),
        (sorry_count == 0, "lean contains sorry"),
    ]
    failed = [msg for ok, msg in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "score": 0, "detail": "; ".join(failed)}))
        return 1

    detail = (
        f"P1=2400/2400 hom+assoc; P2=12/12 GT OLS={p2['ols_gt_gae_vs_log2_jac']['slope']:.4f} "
        f"(beats rho 12/12, 5/5 upper); P3A=0/28 anom (split={p3a['overall_split_rate']:.4f}, "
        f"sqrt_r={p3a['overall_ratio_sqrt']:.4f}); P3B=28/28 n=1 (0 subfields); "
        f"P4=112/112 native rho (OLS {p4['ols_native_rho_ops']['slope']:.4f}), "
        f"112/112 pb rho (OLS {p4['ols_pullback_rho_ops']['slope']:.4f}, {p4['rung18_pullback_rho_vs_native_fmuls']:.2f}x fmul), "
        f"28/28 same-field IC (OLS {p4['ols_same_field_ic_ops']['slope']:.4f}, {p4['rung18_ic_vs_rho_ops']:.1f}x ops / {p4['rung18_ic_vs_rho_fmuls']:.1f}x fmul at 18b); "
        f"wall={data['total_wall_ms']:.0f}ms; lean={thm_count} thms (0 sorry)"
    )
    print(json.dumps({"status": "accept", "score": 2500, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
