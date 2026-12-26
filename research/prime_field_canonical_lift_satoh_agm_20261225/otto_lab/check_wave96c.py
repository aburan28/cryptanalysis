"""Pinned Otto certificate checker for Wave 96C
(PRIME-CANONICAL-LIFT-SATOH-AGM-TEICHMULLER-EC-WALL-20261225 / EXP-PAGM-001).

Verifies:
1. Exact SHA-256 of research/prime_field_canonical_lift_satoh_agm_20261225/results/measurements.json
   and benchmarks/20261225-prime-canonical-lift-satoh-agm/results.json parity.
2. Exact SHA-256, public theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/CanonicalLiftSatohAgmTeichmullerWall.lean.
3. All preregistered Panel 1..5 integrity gates:
   - P1: 16/16 exact Mestre 2-adic AGM matches vs brute force, univariate v_2 = [4,5,7,11,19,35]
   - P2A: 16/16 anomalous Smart O(log p) solves (OLS < 0.25) and 16/16 canonical-lift vanishings
   - P2B: 16/16 exact H_D(j^up) == 0 mod p^4 and 16,000/16,000 Teichmuller [N]P^up == O & log_E == 0
   - P3A: 28,000/28,000 cold Teichmuller [N]P^up == O, 0/28,000 nonzero logs, 28,000/28,000 exact OTP,
          |AUC - 0.5| < 0.03, MI_bc < 0.02 bits, 0/28 cold solves
   - P3B: 28/28 cold curves h(D_pi) OLS slope in [0.40, 0.60]
   - P4: 112/112 verified W=16 negation Pollard rho solves, total_wall_s < 20.0, falsifier_triggered == False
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

    res_path = study_dir / "results" / "measurements.json"
    bench_res_path = repo_root / "benchmarks" / "20261225-prime-canonical-lift-satoh-agm" / "results.json"
    lean_path = study_dir / "lean" / "CanonicalLiftSatohAgmTeichmullerWall.lean"

    for p in (res_path, bench_res_path, lean_path):
        if not p.is_file():
            print(json.dumps({"status": "reject", "detail": f"missing required file: {p}"}))
            return

    res_sha = sha256_file(res_path)
    bench_sha = sha256_file(bench_res_path)
    lean_sha = sha256_file(lean_path)
    if res_sha != bench_sha:
        print(json.dumps({"status": "reject", "detail": "measurements.json and bench results.json sha256 mismatch"}))
        return
    if art.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}))
        return
    if art.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}))
        return

    lean_src = lean_path.read_text(encoding="utf-8")
    # Strip block comments /- ... -/ and line comments -- ... before keyword check
    lean_code = re.sub(r"/-.*?-/", "", lean_src, flags=re.DOTALL)
    lean_code = re.sub(r"--[^\n]*", "", lean_code)
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_code))
    if thm_count < 120:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count {thm_count} < 120"}))
        return
    if re.search(r"\b(sorry|axiom|native_decide)\b", lean_code):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide found in Lean file"}))
        return
    if art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"claimed theorem count != {thm_count}"}))
        return

    m = json.loads(res_path.read_text(encoding="utf-8"))
    if m.get("falsifier_triggered") is not False:
        print(json.dumps({"status": "reject", "detail": "falsifier_triggered is not False"}))
        return
    if m.get("total_wall_s", 999.0) >= 20.0:
        print(json.dumps({"status": "reject", "detail": f"wall time {m.get('total_wall_s')} >= 20s"}))
        return

    p1 = m["panel1"]
    p2a = m["panel2a"]
    p2b = m["panel2b"]
    p3a = m["panel3a"]
    p3b = m["panel3b"]
    p4 = m["panel4"]

    checks = [
        (p1["exact_matches"] == 16 and p1["curves_count"] == 16, "P1 AGM != 16/16"),
        (p1["univariate_agm_v2_sequence"] == [4, 5, 7, 11, 19, 35], "P1 quadratic v_2 mismatch"),
        (p2a["noncanonical_solves"] == 16 and p2a["canonical_lift_vanishings"] == 16, "P2A Smart != 16/16"),
        (p2a["ols_slope_log2_ops_vs_log2_p"] < 0.25, "P2A Smart OLS >= 0.25"),
        (p2b["hd_exact_mod_p4"] == 16, "P2B H_D != 16/16"),
        (p2b["teichmuller_ntorsion_count"] == 16000 and p2b["teichmuller_zero_log_count"] == 16000, "P2B Teichmuller != 16000/16000"),
        (p3a["teichmuller_ntorsion_count"] == 28000 and p3a["nonzero_teichmuller_logs"] == 0, "P3A Teichmuller nonzero logs"),
        (p3a["otp_exact_matches"] == 28000, "P3A OTP != 28000/28000"),
        (abs(p3a["arbitrary_lift_roc_auc"] - 0.5) < 0.03 and p3a["arbitrary_lift_mi_bc_bits"] < 0.02, "P3A leakage threshold violated"),
        (p3a["cold_curves_solved"] == 0, "P3A cold solves != 0"),
        (0.40 <= p3b["ols_slope_log2_h_vs_log2_p"] <= 0.60, "P3B h(D_pi) OLS out of [0.40, 0.60]"),
        (p4["rho_verified_solves"] == 112 and p4["rho_total_trials"] == 112, "P4 Rho != 112/112"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    detail = (
        f"Wave 96C verified: P1 Mestre AGM 16/16 (v2=[4,5,7,11,19,35]), "
        f"P2A Smart 16/16 (OLS={p2a['ols_slope_log2_ops_vs_log2_p']:.4f}) & 16/16 can-vanish, "
        f"P2B CM H_D 16/16 & 16000/16000 Teichmuller zero-log, "
        f"P3A 0/28000 nonzero Teichmuller logs & 28000/28000 OTP (AUC={p3a['arbitrary_lift_roc_auc']:.4f}, MI_bc={p3a['arbitrary_lift_mi_bc_bits']:.5f}b, 0/28 solves), "
        f"P3B h(D_pi) OLS={p3b['ols_slope_log2_h_vs_log2_p']:.4f}, "
        f"P4 112/112 W=16 rho (OLS={p4['rho_ols_slope_vs_n']:.4f}, S={p4['rho_mean_S']:.3f}), "
        f"P5 {thm_count} Core Lean 4 theorems (0 sorry), wall={m['total_wall_s']:.3f}s"
    )
    print(json.dumps({"status": "accept", "detail": detail}))


if __name__ == "__main__":
    main()
