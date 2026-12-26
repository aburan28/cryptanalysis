"""Pinned Otto certificate checker for Wave 102A (EXP-PMWK-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-monsky-washnitzer-kedlaya-cohomology-ec/results.json.
2. All preregistered Panel 1A, 1B, 2, 3A, 3B, and 4 invariants:
   - Panel 1A: 24/24 exact Deuring Hasse A_p == t mod p, 5/5 SS (0 FP), 5/5 Anom (0 FP).
   - Panel 1B: 16/16 exact Z/p^2 Z Kedlaya MW Tr(M_F) == t mod p^2 and det(M_F) == p mod p^2.
   - Panel 2: 16/16 anomalous A_p == 1, 64/64 exact Smart & W=16 rho solves, Smart OLS <= 0.15,
     20b Smart speedup > 10x over W=16 rho.
   - Panel 3A: 28/28 gcd(N,p)=1, 0/28 anomalous/SS, 28,000/28,000 exact Teichmuller reduction
     and exact Coleman annihilation (0 mod p), rand/zero lift max |Z| < 4.0, 0/28 cold solves.
   - Panel 3B: 28 curves, 28,000 targets, MW 1-form u0/u1/u2 + Legendre max |Z| < 4.0, 0/28 solves.
   - Panel 4: 112/112 verified W=16 negation Pollard rho cold solves, OLS in [0.40, 0.60], 0/28 MW/Smart.
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/MonskyWashnitzerKedlayaCohomologyEcWall.lean.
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
        / "20261225-prime-monsky-washnitzer-kedlaya-cohomology-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "MonskyWashnitzerKedlayaCohomologyEcWall.lean"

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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (d["falsifier_triggered"] is False, "falsifier_triggered != false"),
        (d["verdict"] == "CLOSED_OBSTRUCTED", "verdict != CLOSED_OBSTRUCTED"),
        (p1a["total_curves"] == 24 and p1a["exact_ap_eq_t_mod_p"] == 24, "P1A Hasse != 24/24"),
        (p1a["supersingular_tp"] == 5 and p1a["supersingular_fp"] == 0, "P1A SS classification failed"),
        (p1a["anomalous_tp"] == 5 and p1a["anomalous_fp"] == 0, "P1A Anom classification failed"),
        (p1b["total_curves"] == 16 and p1b["exact_trace_mod_p2"] == 16 and p1b["exact_det_mod_p2"] == 16, "P1B Kedlaya MW != 16/16"),
        (p2["total_curves"] == 16 and p2["hasse_ap_eq_1_curves"] == 16, "P2 A_p==1 != 16/16"),
        (p2["total_targets"] == 64 and p2["smart_verified"] == 64 and p2["rho_verified"] == 64, "P2 solves != 64/64"),
        (p2["smart_ols_slope"] <= 0.15 and p2["speedup_20b_ratio"] > 10.0, "P2 Smart O(log p) gate failed"),
        (p3a["total_curves"] == 28 and p3a["gcd_n_p_eq_1_curves"] == 28, "P3A gcd(N,p)=1 != 28/28"),
        (p3a["anomalous_curves"] == 0 and p3a["supersingular_curves"] == 0, "P3A cold curve contamination"),
        (p3a["total_targets"] == 28000 and p3a["teich_red_ok"] == 28000 and p3a["teich_coleman_zero"] == 28000, "P3A Teich annihilation != 28000/28000"),
        (p3a["rand_lift_max_abs_z"] < 4.0 and p3a["zero_lift_max_abs_z"] < 4.0 and p3a["cold_curves_solved"] == 0, "P3A lift wall failed"),
        (p3b["total_curves"] == 28 and p3b["max_abs_z"] < 4.0 and p3b["leaking_curves_z_ge_4"] == 0 and p3b["cold_curves_solved"] == 0, "P3B 1-form wall failed"),
        (p4["total_targets"] == 112 and p4["rho_verified"] == 112, "P4 Rho != 112/112"),
        (0.40 <= p4["rho_ols_slope"] <= 0.60, "P4 Rho OLS out of [0.40, 0.60]"),
        (p4["mw_matrix_cold_solves"] == 0 and p4["smart_coleman_cold_solves"] == 0 and p4["mw_1form_cold_solves"] == 0, "P4 cold MW/Smart solves != 0"),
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
        and not ln.strip().startswith("#print axioms")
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
                    f"Wave 102A verified: P1A Hasse 24/24, P1B Kedlaya MW 16/16, "
                    f"P2 Anom Smart 64/64 (OLS={p2['smart_ols_slope']:.4f}, 20b={p2['speedup_20b_ratio']:.2f}x), "
                    f"P3A Teich-0 28000/28000 (max|Z|={p3a['zero_lift_max_abs_z']:.2f}), "
                    f"P3B MW 1-forms max|Z|={p3b['max_abs_z']:.2f} (0/28 solves), "
                    f"P4 Rho 112/112 (OLS={p4['rho_ols_slope']:.4f}), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
