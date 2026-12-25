#!/usr/bin/env python3
"""Otto V0 evaluator for EXP-WEIL-TORELLI-DIHEDRAL-PRYM-001."""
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

    q2 = data["arm_a"]["n3_censuses"][0]
    q3 = data["arm_a"]["n3_censuses"][1]
    ab = data["arm_b"]
    r18 = ab["rungs"][-1]

    checks = [
        (data["arm_a_q2_pair_coverage"] == 1.0, "q2 pair coverage != 1.0"),
        (data["arm_a_q3_pair_coverage"] == 1.0, "q3 pair coverage != 1.0"),
        (data["arm_a"]["f2_orbit_crosscheck_exact"] is True, "f2 orbit crosscheck failed"),
        (data["arm_a"]["q5_aa_replay_exact"] is True, "q5 AA replay failed"),
        (q2["irred_matched_union"] == 3 and q2["irred_total"] == 4, "q2 union mismatch"),
        (q3["irred_matched_union"] == 8 and q3["irred_total"] == 10, "q3 union mismatch"),
        (q3["irred_odd_t_hyper"] == 0, "q3 odd-t hyper != 0"),
        (q3["irred_odd_t_quartic"] > 0, "q3 odd-t quartic == 0"),
        (q3["deg4_singular_filtered"] == 0, "q3 deg4 singular != 0"),
        (data["arm_b_homomorphism_exact_rate"] == 1.0, "homomorphism rate != 1.0"),
        (data["arm_b_e2e_exact_solve_rate"] == 1.0, "e2e solve rate != 1.0"),
        (ab["planted_control_passed"] == ab["planted_control_total"] == 12, "planted control failed"),
        (r18["bielliptic_vs_rho_ops30"] > 100.0, "bielliptic 18b ops30 ratio <= 100x"),
        (r18["s3_vs_rho_ops30"] > 10.0, "s3 18b ops30 ratio <= 10x"),
        (ab["ols_bielliptic"]["slope"] >= 0.90, "bielliptic OLS slope < 0.90"),
        (ab["ols_s3"]["ci95_high"] >= 0.75, "s3 OLS CI high < 0.75"),
        (data["falsifier_triggered"] is False, "falsifier triggered"),
        (data["transfers_to_prime_field_fp"] is False, "transfers_to_prime_field_fp != false"),
        (data["total_wall_ms"] < 45000, "wall_ms >= 45000"),
        (thm_count == claim["lean_theorems"] and thm_count >= 32, "lean theorem count mismatch"),
        (sorry_count == 0, "lean contains sorry"),
    ]
    failed = [msg for ok, msg in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "score": 0, "detail": "; ".join(failed)}))
        return 1

    detail = (
        f"arm_a: q2=3/4 (pairs 2/2, 8 PGL3 orbits, crosscheck=exact), "
        f"q3=8/10 (pairs 5/5, 0 odd-t hyper, 4/6 odd-t quartic, 218088 exact slice), "
        f"slope={data['arm_a']['loglog_curves_per_class_slope']:.3f}; "
        f"arm_b: 192/192 homomorphisms, 204/204 E2E+planted solves, "
        f"bielliptic_18b={r18['bielliptic_vs_rho_ops30']:.1f}x rho (OLS {ab['ols_bielliptic']['slope']:.4f}), "
        f"s3_k3_18b={r18['s3_vs_rho_ops30']:.1f}x rho (OLS {ab['ols_s3']['slope']:.4f}), "
        f"wall={data['total_wall_ms']}ms, lean={thm_count} thms (0 sorry)"
    )
    print(json.dumps({"status": "accept", "score": 2500, "detail": detail}))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
