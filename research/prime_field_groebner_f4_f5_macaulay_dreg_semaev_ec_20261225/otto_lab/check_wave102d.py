"""Pinned Otto certificate checker for Wave 102D (EXP-PGRB-001,
PRIME-GROEBNER-F4-F5-MACAULAY-DEGREE-OF-REGULARITY-SEMAEV-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-groebner-f4-f5-macaulay-dreg-semaev-ec/results.json.
2. All preregistered Panel 1, 2, 3A, 3B, and 4 integrity gates:
   - Panel 1: 48/48 low-degree F_p systems verified, OLS sparse_fmuls slope in [-0.05, 0.05].
   - Panel 2: 32/32 F_2 systems verified in both explicit and multilinear M_D, exact parity,
     max_d_sol <= 3, and all multilinear columns <= 2^n.
   - Panel 3A: 16/16 curves with 0 drops below B, D_sol == 2*B + 1, 16/16 exact pair recovery,
     OLS sparse_fmuls vs log2(B) >= 3.70 and full_dense vs log2(D_sol) >= 5.00.
   - Panel 3B/4: 28,000/28,000 absolutely irreducible S_3 targets, 28/28 minimal deg(Phi_B)==B,
     112/112 W=16 Pollard rho solves verified, peak RAM < 2048 B, rho OLS ops30 in [0.44, 0.56],
     0/28 cold curves beating Pollard rho, and 18b m=3 sparse F4 / rho > 1000x.
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/GroebnerF4F5MacaulayDregSemaevEcWall.lean.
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
        / "20261225-prime-groebner-f4-f5-macaulay-dreg-semaev-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "GroebnerF4F5MacaulayDregSemaevEcWall.lean"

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
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b4 = d["panel3b4_summary"]

    checks = [
        (p1["total_systems"] == 48 and p1["verified_systems"] == 48, "panel1 != 48/48"),
        (abs(p1["ols_sparse_fmuls_vs_p"]["slope"]) <= 0.05, "panel1 slope outside [-0.05, 0.05]"),
        (p2["total_systems"] == 32 and p2["verified_explicit"] == 32 and p2["verified_multilinear"] == 32, "panel2 != 32/32"),
        (p2["parity_exact_count"] == 32 and p2["max_d_sol"] <= 3 and p2["all_ml_cols_le_2_pow_n"], "panel2 cap/degree gate failed"),
        (p3a["total_curves"] == 16 and p3a["zero_drops_below_b_count"] == 16, "panel3a zero drops below B != 16/16"),
        (p3a["d_sol_eq_2b_plus_1_count"] == 16 and p3a["exact_root_recovered_count"] == 16, "panel3a D_sol=2B+1 != 16/16"),
        (p3a["ols_sparse_fmuls_vs_b"]["slope"] >= 3.70, "panel3a sparse_fmuls slope < 3.70"),
        (p3a["ols_full_dense_vs_dsol"]["slope"] >= 5.00, "panel3a full_dense vs D_sol slope < 5.00"),
        (p3b4["total_curves"] == 28 and p3b4["total_s3_targets"] == 28000 and p3b4["total_s3_irreducible"] == 28000, "panel3b S3 irred != 28000/28000"),
        (p3b4["phi_b_minimal_verified_curves"] == 28, "panel3b Phi_B minimal != 28/28"),
        (p3b4["total_rho_solves"] == 112 and p3b4["total_rho_verified"] == 112, "panel4 rho != 112/112"),
        (p3b4["max_rho_peak_ram_bytes"] < 2048, "panel4 rho RAM >= 2048 B"),
        (0.44 <= p3b4["ols_rho_ops30"]["slope"] <= 0.56, "panel4 rho ops30 slope outside [0.44, 0.56]"),
        (p3b4["cold_curves_f4_beats_rho"] == 0, "cold_curves_f4_beats_rho != 0"),
        (p3b4["ols_m3_cols"]["slope"] >= 0.62 and p3b4["ols_m3_sparse_la"]["slope"] >= 1.24, "m3 slopes below gate"),
        (p3b4["ols_m4_cols"]["slope"] >= 0.65 and p3b4["ols_m4_sparse_la"]["slope"] >= 1.30, "m4 slopes below gate"),
        (p3b4["bits18_mean_m3_sparse_over_rho"] > 1000.0, "18b m3 sparse/rho <= 1000x"),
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
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 102D verified: P1 48/48 (slope {p1['ols_sparse_fmuls_vs_p']['slope']:.4f}), "
                    f"P2 32/32 F2 (D<=3, ml<=2^n), P3A 16/16 S3+Phi_B (D_sol=2B+1, sf slope {p3a['ols_sparse_fmuls_vs_b']['slope']:.4f}), "
                    f"P3B 28000/28000 irred S3 + 28/28 Phi_B, P4 112/112 W=16 rho (slope {p3b4['ols_rho_ops30']['slope']:.4f}, "
                    f"{p3b4['max_rho_peak_ram_bytes']} B, 18b m3/rho={p3b4['bits18_mean_m3_sparse_over_rho']:.1f}x, 0/28 beat rho), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
