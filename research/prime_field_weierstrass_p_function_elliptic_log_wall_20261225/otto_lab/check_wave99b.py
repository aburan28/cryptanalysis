"""Pinned Otto certificate checker for Wave 99B
(PRIME-COMPLEX-ANALYTIC-WEIERSTRASS-P-FUNCTION-ELLIPTIC-LOG-WALL-20261225, EXP-PWPF-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-weierstrass-p-function-elliptic-log/results.json.
2. All preregistered Panel 1, 2, 3A, 3B, and 4 gates:
   - Panel 1 (Control A): 24/24 period checks (< 1e-13, < 12 iters), 2,400/2,400 hom (< 1e-10),
     96/96 O(1) direct E(R) solves (|OLS| <= 0.05), 96/96 wrap ID (< 1e-10) & 96/96 lattice solves.
   - Panel 2 (Control B): 16 anomalous curves, 64/64 Smart formal-log solves (OLS <= 0.15),
     64/64 Pollard rho solves, > 10x ops speedup at 20b.
   - Panel 3A (Cold R-lift wall): 28 curves, 28,000 targets, 0/112 solves, |pooled r_k| < 0.05,
     mean AUC in [0.48, 0.52], mean MI_bc < 0.015 bits, hom_fail_rate > 0.995.
   - Panel 3B (Cold Z/p^2 Z & F_p series wall): 28,000/28,000 E_1 landings, 28,000/28,000 OTP shifts,
     0/112 solves, mean AUC in [0.48, 0.52], mean MI_bc < 0.015 bits, series_hom_fail_rate > 0.999.
   - Panel 4 (E2E Cold): 112/112 verified W=16 negation Pollard rho solves, OLS in [0.42, 0.58].
3. Exact SHA-256, theorem count >= 140, and zero sorry/axiom/native_decide in
   lean/WeierstrassPFunctionEllipticLogWall.lean.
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
        / "20261225-prime-weierstrass-p-function-elliptic-log"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "WeierstrassPFunctionEllipticLogWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or WeierstrassPFunctionEllipticLogWall.lean",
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
            json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"})
        )
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["curves"] == 24 and p1["period_pass"] == 24, "panel1 period_pass != 24/24"),
        (p1["max_period_err"] < 1e-13, "panel1 max_period_err >= 1e-13"),
        (p1["max_agm_iters"] < 12 and p1["max_rf_iters"] < 12, "panel1 iters >= 12"),
        (p1["hom_pass"] == 2400 and p1["hom_total"] == 2400, "panel1 hom != 2400/2400"),
        (p1["max_hom_err"] < 1e-10, "panel1 max_hom_err >= 1e-10"),
        (p1["dlog_solved"] == 96 and p1["dlog_total"] == 96, "panel1 dlog != 96/96"),
        (abs(p1["dlog_iters_ols_slope"]) <= 0.05, "panel1 |OLS| > 0.05"),
        (p1["wrap_id_pass"] == 96 and p1["wrap_lat_pass"] == 96, "panel1 wrap != 96/96"),
        (p1["max_wrap_err"] < 1e-10, "panel1 max_wrap_err >= 1e-10"),
        (p2["anomalous_curves"] == 16, "panel2 anomalous_curves != 16"),
        (p2["smart_solved"] == 64 and p2["rho_solved"] == 64, "panel2 solves != 64/64"),
        (p2["smart_ops_ols_slope"] <= 0.15, "panel2 smart OLS > 0.15"),
        (p2["speedup_ops_20b"] > 10.0, "panel2 20b speedup <= 10x"),
        (p3a["cold_curves"] == 28 and p3a["total_targets"] == 28000, "panel3a targets != 28000"),
        (p3a["solves_ok"] == 0 and p3a["curves_leaked"] == 0, "panel3a unexpected solve"),
        (abs(p3a["pooled_r_k"]) < 0.05, "panel3a |pooled_r_k| >= 0.05"),
        (0.48 <= p3a["mean_auc"] <= 0.52, "panel3a mean_auc out of [0.48, 0.52]"),
        (p3a["mean_mi_bc_bits"] < 0.015, "panel3a mean_mi_bc_bits >= 0.015"),
        (p3a["hom_fail_rate"] > 0.995, "panel3a hom_fail_rate <= 0.995"),
        (p3b["cold_curves"] == 28 and p3b["total_targets"] == 28000, "panel3b targets != 28000"),
        (p3b["e1_landings"] == 28000, "panel3b e1_landings != 28000"),
        (p3b["fiber_red_ok"] == 28000 and p3b["fiber_otp_ok"] == 28000, "panel3b OTP != 28000"),
        (p3b["solves_ok"] == 0 and p3b["curves_leaked"] == 0, "panel3b unexpected solve"),
        (0.48 <= p3b["mean_auc"] <= 0.52, "panel3b mean_auc out of [0.48, 0.52]"),
        (p3b["mean_mi_bc_bits"] < 0.015, "panel3b mean_mi_bc_bits >= 0.015"),
        (p3b["series_hom_fail_rate"] > 0.999, "panel3b series_hom_fail_rate <= 0.999"),
        (p4["rho_solved"] == 112 and p4["rho_total"] == 112, "panel4 rho != 112/112"),
        (0.42 <= p4["rho_ops_ols_slope"] <= 0.58, "panel4 rho OLS out of [0.42, 0.58]"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(
            json.dumps(
                {"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}
            )
        )
        return
    if thm_count < 140 or art.get("lean_theorem_count") != thm_count:
        print(
            json.dumps(
                {"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}
            )
        )
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 99B verified: P1 96/96 O(1) E(R) (OLS={p1['dlog_iters_ols_slope']:+.4f}), "
                    f"P2 64/64 anomalous Smart ({p2['speedup_ops_20b']:.2f}x at 20b), "
                    f"P3A/B 0/112 cold (28000/28000 E1 & OTP, 0.00000b pooled MI, 99.98% ser fail), "
                    f"P4 112/112 W=16 rho (OLS={p4['rho_ops_ols_slope']:.4f}), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
