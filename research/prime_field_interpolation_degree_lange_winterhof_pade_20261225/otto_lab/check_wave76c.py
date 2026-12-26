"""Pinned Otto certificate checker for Wave 76C (PRIME-INTERPOLATION-DEGREE-LANGE-WINTERHOF-PADE-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-interpolation-degree-lange-winterhof-pade/results.json.
2. All preregistered Panels 1-4 integrity gates:
   - Panel 1: 12/12 additive, 12/12 planted rational (deg<=4), 12/12 sparse (t=4) exact recovery & 100% holdout, 20b speedup > 100x.
   - Panel 2: 12/12 F_p* index polynomial exact match, 16/16 full half-curve E(F_p) deg>=M-2 and Pade>=M-2.
   - Panel 3: 35 cold 12..18b curves, 175/175 deg>=M-2 across k_contig/k_rand/LSB/MSB, max |Z| < 2.0,
     140/140 Pade>=M-2 for k_contig and k_rand + 70/70 Boolean, 105/105 LSB + 105/105 MSB exact AI.
   - Panel 4: 21 curves, 84/84 rho + 21/21 Lagrange + 21/21 Pade + 21/21 planted verified solves,
     O(1) planted < O(N^(1/2)) rho < Omega(N) Lagrange/Pade scaling separation, rho RAM < 2048 B.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/LangeWinterhofPade.lean.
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
        / "20261225-prime-interpolation-degree-lange-winterhof-pade"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "LangeWinterhofPade.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or LangeWinterhofPade.lean"}))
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
    ols = p4["ols_ops30"]

    checks = [
        (p1["additive_exact"] == 12 and p1["additive_holdout_ok"] == p1["additive_holdout_total"], "p1 additive != 100%"),
        (p1["rational_exact"] == 12 and p1["rational_holdout_ok"] == p1["rational_holdout_total"], "p1 rational != 100%"),
        (p1["sparse_exact"] == 12 and p1["sparse_holdout_ok"] == p1["sparse_holdout_total"], "p1 sparse != 100%"),
        (p1["ref_20b_speedup_ops30"] > 100.0, "p1 20b planted speedup <= 100x"),
        (p2["fpstar_exact_matches"] == 12, "p2 fpstar != 12/12"),
        (p2["ec_deg_ge_m_minus_2"] == 16 and p2["ec_pade_ge_m_minus_2"] == 16, "p2 full half-curve != 16/16"),
        (p3["total_curves"] == 35 and p3["k_contig_ge_m_minus_2"] == 175 and p3["k_rand_ge_m_minus_2"] == 175, "p3 lagrange k != 175/175"),
        (p3["lsb_ge_m_minus_2"] == 175 and p3["msb_ge_m_minus_2"] == 175, "p3 lagrange LSB/MSB != 175/175"),
        (p3["max_abs_z_lagrange"] < 2.0, "p3 max |Z| >= 2.0"),
        (p3["pade_contig_ge_m_minus_2"] == 140 and p3["pade_rand_ge_m_minus_2"] == 140, "p3 pade != 140/140"),
        (p3["pade_bool_m64_ge_m_minus_2"] == 70, "p3 pade bool != 70/70"),
        (p3["ai_lsb_exact"] == 105 and p3["ai_msb_exact"] == 105, "p3 AI != 210/210"),
        (p4["total_rho_verified"] == 84 and p4["total_lagrange_verified"] == 21 and p4["total_pade_verified"] == 21 and p4["total_planted_verified"] == 21, "p4 verified solves mismatch"),
        (p4["max_rho_peak_bytes"] < 2048, "p4 rho RAM >= 2048 B"),
        (abs(ols["planted_rational_eval"]["slope"]) < 0.05, "p4 planted slope not O(1)"),
        (0.42 <= ols["rho_neg_w16"]["slope"] <= 0.56, "p4 rho slope outside [0.42, 0.56]"),
        (ols["lagrange_interp_solver"]["slope"] >= 0.85 and ols["pade_rational_solver"]["slope"] >= 0.85, "p4 interp/pade slope < 0.85"),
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
        and "#print axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"Lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 76C verified: P1 36/36 controls (20b speedup {p1['ref_20b_speedup_ops30']:.1f}x), "
                    f"P2 12/12 F_p* + 16/16 E(F_p), P3 35 curves (700/700 deg>=M-2, max|Z|={p3['max_abs_z_lagrange']:.2f}, "
                    f"350/350 Pade>=M-2, 210/210 AI), P4 147/147 solves (rho {ols['rho_neg_w16']['slope']:.3f} vs "
                    f"Lagrange {ols['lagrange_interp_solver']['slope']:.3f} / Pade {ols['pade_rational_solver']['slope']:.3f}), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
