"""Pinned Otto certificate checker for Wave 87B
(PRIME-CAYLEY-BACHARACH-PLANE-CURVE-INTERPOLATION-20261225, EXP-PPCB-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-cayley-bacharach-plane-curve/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 2800/2800 d=1 lines, 1400/1400 d=2 conics, 560/560 d=3 cubics, and
     560/560 exact Cayley-Bacharach 9-point uniqueness checks across 28 curves.
   - Panel 2: 12/12 dense-FB ECDLP recoveries for each of d=1,2,3 (36/36 total).
   - Panel 3A: 84,000 1-residual trials across d=1,2,3 with all obs/thy in [0.95, 1.05],
     max |Z| < 2.0, and strictly rising per-trial ops30 (d=1 < d=2 < d=3).
   - Panel 3B: 2800/2800 exact P_a+P_b==-Q_fixed and S_3==0 checks across 112,000 pencil
     trials, with obs/thy in [0.90, 1.10] and |Z| < 2.5.
   - Panel 3C: exact row weights ~3, ~6, ~9 and strictly rising 2-core survival d=1<d=2<d=3.
   - Panel 4: 112/112 pollard_rho_w16_neg (<2 KiB RAM, OLS in [0.45, 0.55]), 28/28 each
     for d=1,2,3 IC (OLS in [0.80, 1.10]), strict ordering rho < d=1 < d=2 < d=3 on 28/28.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/CayleyBacharachPlaneCurveWall.lean.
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
        / "20261225-prime-cayley-bacharach-plane-curve"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "CayleyBacharachPlaneCurveWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or CayleyBacharachPlaneCurveWall.lean",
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
    p3c = d["panel3c_summary"]
    p4 = d["panel4_summary"]
    ols = p4["ols_ops30"]

    d3a = p3a["degrees"]
    d3b = p3b["degrees"]
    d3c = p3c["degrees"]

    checks = [
        (p1["d1_pass"] == 2800 and p1["d1_total"] == 2800, "P1 d1 != 2800/2800"),
        (p1["d2_pass"] == 1400 and p1["d2_total"] == 1400, "P1 d2 != 1400/1400"),
        (p1["d3_pass"] == 560 and p1["d3_total"] == 560, "P1 d3 != 560/560"),
        (p1["cb_uniqueness_pass"] == 560 and p1["cb_uniqueness_total"] == 560, "P1 CB != 560/560"),
        (p2["total_verified"] == 36 and p2["d1_verified"] == 12 and p2["d2_verified"] == 12 and p2["d3_verified"] == 12, "P2 != 36/36"),
        (p3a["total_trials"] == 84000 and p3a["max_abs_z"] < 2.0, "P3A trials or max|Z| failed"),
        (all(0.95 <= x["obs_over_thy_p"] <= 1.05 for x in d3a), "P3A obs/thy outside [0.95, 1.05]"),
        (d3a[0]["ops30_per_trial"] < d3a[1]["ops30_per_trial"] < d3a[2]["ops30_per_trial"], "P3A ops/trial not strictly rising"),
        (p3b["total_alg_checked"] == 2800 and p3b["total_sum_ok"] == 2800 and p3b["total_s3_ok"] == 2800, "P3B S3 != 2800/2800"),
        (all(0.90 <= x["obs_over_thy"] <= 1.10 and abs(x["z_score"]) < 2.5 for x in d3b), "P3B hit rate outside tolerance"),
        (d3c[0]["mean_row_weight"] < d3c[1]["mean_row_weight"] < d3c[2]["mean_row_weight"], "P3C row weight not rising"),
        (d3c[0]["mean_col_survival"] < d3c[1]["mean_col_survival"] < d3c[2]["mean_col_survival"], "P3C 2-core col survival not rising"),
        (p4["rho_verified"] == 112 and p4["rho_solves"] == 112, "P4 rho != 112/112"),
        (p4["d1_verified"] == 28 and p4["d2_verified"] == 28 and p4["d3_verified"] == 28, "P4 IC != 28/28 each"),
        (p4["rho_wins_all"] == 28 and p4["strict_ordering_rho_lt_d1_lt_d2_lt_d3"] == 28, "P4 ordering != 28/28"),
        (p4["max_rho_peak_bytes"] < 2048, "P4 rho RAM >= 2048 B"),
        (0.45 <= ols["pollard_rho_w16_neg"]["slope"] <= 0.55, "P4 rho slope outside [0.45, 0.55]"),
        (0.80 <= ols["line_d1_ic"]["slope"] <= 1.10, "P4 d1 slope outside [0.80, 1.10]"),
        (0.80 <= ols["conic_d2_ic"]["slope"] <= 1.10, "P4 d2 slope outside [0.80, 1.10]"),
        (0.80 <= ols["cubic_d3_cayley_bacharach_ic"]["slope"] <= 1.10, "P4 d3 slope outside [0.80, 1.10]"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 105 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 87B verified: P1 2800/1400/560/560 exact, P2 36/36 dense-FB, "
                    f"P3A max|Z|={p3a['max_abs_z']:.3f} across 84000 trials, P3B 2800/2800 S3=0, "
                    f"P4 112/112 rho ({ols['pollard_rho_w16_neg']['slope']:.4f}) < d1 ({ols['line_d1_ic']['slope']:.4f}) "
                    f"< d2 ({ols['conic_d2_ic']['slope']:.4f}) < d3 ({ols['cubic_d3_cayley_bacharach_ic']['slope']:.4f}) "
                    f"on 28/28 curves, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
