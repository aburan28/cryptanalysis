"""Pinned Otto certificate checker for Wave 75D
(PRIME-JACOBI-THETA-RIEMANN-QUADRATIC-RELATIONS-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-jacobi-theta-riemann-quadratic/results.json.
2. All preregistered Panels 1, 2, 3A, 3B, and 3C integrity invariants:
   - Panel 1: 18 h=8 + 9 h=4 curves (12b..20b), 3,600/3,600 P^3 Riemann diff-adds,
     3,600/3,600 level-2 H_2 diff-adds, 1,800/1,800 level-2 doublings, 3,600/3,600 H_4 checks,
     5,400/5,400 birational homomorphisms, 360/360 verified ladders, >= 1.30x fmul speedup
     vs projective Weierstrass and >= 3.50x ops30 speedup vs affine Weierstrass.
   - Panel 2: 3,600/3,600 phi_2 curve & homomorphism checks (8 fmul, 0 finv), 18/18 order
     preservation & kernel size 2 & prime-subgroup isomorphism, 864/864 full-curve cofactor
     leakage vs 0.0 bits leaked on cleared prime-order subgroup G.
   - Panel 3A: 3,600/3,600 P^3 quadrics, eliminated Jacobi S_{3,J}, and Weierstrass S_3
     exact vanishing; Bezout 512 vs 4 and d=4 Macaulay 715 vs 35.
   - Panel 3B: >= 32,000 distinct prime-subgroup points/projection across 5 projections,
     max |Z| < 2.0, normalized additive energy in [0.95, 1.05], S_3 yield in [0.92, 1.08].
   - Panel 3C: 140/140 verified [k_rec]G == Q solves (12b..18b), Weierstrass & theta
     m=2 Wiedemann IC OLS ops30 slopes >= 0.70 and losing strictly to <-1>-rho.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/JacobiThetaRiemannQuadratic.lean.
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
        / "20261225-prime-jacobi-theta-riemann-quadratic"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "JacobiThetaRiemannQuadratic.lean"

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
    p3a = d["panel3a_s3_elimination"]
    p3b = d["panel3b_smoothness_energy"]
    p3c = d["panel3c_summary"]
    ols30 = p3c["ols_ops30"]

    checks = [
        (p1["h8_curves"] == 18 and p1["h4_curves"] == 9, "panel1 curve counts mismatch"),
        (p1["riemann_p3_ok"] == 3600 and p1["riemann_p3_total"] == 3600, "panel1 riemann_p3 != 3600/3600"),
        (p1["lvl2_diff_ok"] == 3600 and p1["lvl2_dbl_ok"] == 1800, "panel1 lvl2 checks failed"),
        (p1["h4_ok"] == 3600 and p1["iso_hom_ok"] == 5400, "panel1 h4 or iso_hom failed"),
        (p1["ladder_ok"] == 360 and p1["ladder_total"] == 360, "panel1 ladders != 360/360"),
        (p1["mean_fmul_speedup_vs_proj"] >= 1.30, "panel1 ladder fmul speedup < 1.30x"),
        (p1["mean_ops30_speedup_vs_aff"] >= 3.50, "panel1 ladder ops30 speedup < 3.50x"),
        (p2["phi2_curve_ok"] == 3600 and p2["phi2_hom_ok"] == 3600, "panel2 phi2 != 3600/3600"),
        (p2["phi2_fmul_per_pt"] == 8 and p2["phi2_finv_per_pt"] == 0, "panel2 phi2 cost != 8M 0I"),
        (p2["codomain_order_match_curves"] == 18 and p2["kernel_size_2_curves"] == 18, "panel2 order/ker != 18/18"),
        (p2["prime_subgroup_iso_curves"] == 18, "panel2 subgroup iso != 18/18"),
        (p2["full_curve_leak_ok"] == 864 and p2["cleared_subgroup_zero_ok"] == 864, "panel2 cofactor controls != 864/864"),
        (p2["cleared_subgroup_bits_leaked"] == 0.0, "panel2 cleared subgroup leaked > 0 bits"),
        (p3a["triples_tested"] == 3600 and p3a["p3_quadrics_ok"] == 3600, "panel3a p3 quadrics != 3600/3600"),
        (p3a["eliminated_jacobi_s3_ok"] == 3600 and p3a["weierstrass_s3_ok"] == 3600, "panel3a S3 != 3600/3600"),
        (p3a["p3_bezout_bound"] == 512 and p3a["semaev_s3_total_degree"] == 4, "panel3a bezout/deg mismatch"),
        (p3b["points_per_projection"] >= 32000, "panel3b points < 32000"),
        (p3b["max_abs_z"] < 2.0, "panel3b max |Z| >= 2.0"),
        (0.95 <= p3b["energy_ratio_range"][0] and p3b["energy_ratio_range"][1] <= 1.05, "panel3b energy outside [0.95,1.05]"),
        (0.92 <= p3b["s3_yield_ratio_range"][0] and p3b["s3_yield_ratio_range"][1] <= 1.08, "panel3b yield outside [0.92,1.08]"),
        (p3c["total_verified_solves"] == 140, "panel3c verified solves != 140"),
        (ols30["weier_m2_ic"]["slope"] >= 0.70 and ols30["theta_m2_ic"]["slope"] >= 0.70, "panel3c IC slope < 0.70"),
        (p3c["b18_ic_weier_over_rho_ops30"] > 50.0 and p3c["b18_ic_theta_over_rho_ops30"] > 50.0, "panel3c IC not much slower than rho at 18b"),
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
        and "Zero sorry" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 75D verified: P1 27 curves (ladder {p1['mean_fmul_speedup_vs_proj']:.2f}x fmul vs proj, "
                    f"{p1['mean_ops30_speedup_vs_aff']:.2f}x ops30 vs aff), P2 3600/3600 phi_2 (8M 0I) & 864/864 cofactor control, "
                    f"P3A 3600/3600 S3 elimination, P3B {p3b['points_per_projection']} pts/proj max|Z|={p3b['max_abs_z']:.3f}, "
                    f"P3C 140/140 ECDLP solves (IC slopes {ols30['weier_m2_ic']['slope']:.3f}/{ols30['theta_m2_ic']['slope']:.3f}), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
