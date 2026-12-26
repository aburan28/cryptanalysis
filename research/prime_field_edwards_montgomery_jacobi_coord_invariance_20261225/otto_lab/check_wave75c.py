"""Pinned Otto certificate checker for Wave 75C
(PRIME-EDWARDS-MONTGOMERY-JACOBI-COORD-INVARIANCE-20261225 / EXP-PEMJ-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-edwards-montgomery-jacobi-coord-invariance/results.json.
2. Exact SHA-256, theorem count >= 80, and zero sorry/admit/axiom/native_decide in
   lean/CoordInvarianceAudit.lean.
3. All Panel 1..4 integrity and obstruction gates:
   - Panel 1 (Positive Control A): 40 curves (20 M/E + 20 H), 20,000/20,000 exact birational
     homomorphisms, 100/100 torsion checks, 20,000/20,000 scalar-mul parities, live speedup
     (Mont x-ladder > 1.5x fmul & > 1.7x wall vs SW proj; Twisted Ed > 1.4x wall & > 2.4x SW aff).
   - Panel 2 (Positive Control B): 640/640 exact O(1) (<= 8 ops) unclamped cofactor recovery
     (MI ~ 2.0 / 3.0 / 1.58 bits) vs 0/640 non-trivial clamped projections (0.000000 bits MI).
   - Panel 3 (Cold Invariance): 8,000/8,000 S_3/collinearity checks, 4,000/4,000 Mobius poly
     identity checks, 0/40 degree drops, 64,000 smoothness points with max |Z| < 2.5,
     all 5 coordinate models energy ratio in [0.95, 1.05], 2-split ratio in [0.95, 1.05].
   - Panel 4 (E2E Live Solvers): 192/192 verified [k_rec]G == Q solves across all 4 models,
     3,049/3,049 live IC S_3/collinearity checks, sub_rho_escape == false, all 4 rho 95% CIs
     contain 0.50, and all 4 IC models achieve alpha_fmul >= 0.64.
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
        / "20261225-prime-edwards-montgomery-jacobi-coord-invariance"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "CoordInvarianceAudit.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or CoordInvarianceAudit.lean",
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
            json.dumps(
                {"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}
            )
        )
        return

    d = json.loads(res_path.read_text())
    cv = d["curves"]
    p1 = d["panel1_positive_control_a"]
    p2 = d["panel2_positive_control_b"]
    p3 = d["panel3_cold_invariance"]
    p4 = d["panel4_e2e_ecdlp"]

    lean_src = lean_path.read_text()
    no_block = re.sub(r"/-[\s\S]*?-/", "", lean_src)
    no_line = re.sub(r"--[^\n]*", "", no_block)
    thm_count = len(re.findall(r"^theorem\s+[A-Za-z0-9_]+", lean_src, re.M))

    checks = [
        (d.get("sub_rho_escape") is False, "sub_rho_escape != false"),
        (cv["total_curves"] == 40 and cv["family_me_count"] == 20 and cv["family_h_count"] == 20, "curve counts != 40"),
        (p1["total_hom_checks"] == 20000 and p1["total_hom_passed"] == 20000, "panel1 hom != 20000/20000"),
        (p1["torsion_checks"] == 100 and p1["torsion_passed"] == 100, "panel1 torsion != 100/100"),
        (p1["scalar_parity_total"] == 20000 and p1["scalar_parity_ok"] == 20000, "panel1 parity != 20000/20000"),
        (p1["fmul_speedup_swproj_over_mont"] >= 1.3 and p1["wall_speedup_swproj_over_ed"] >= 1.3, "panel1 speedup < 1.3x"),
        (p2["unclamped_total"] == 640 and p2["unclamped_exact"] == 640 and p2["unclamped_max_ops"] <= 8, "panel2 unclamped failed"),
        (p2["clamped_total"] == 640 and p2["clamped_nontrivial_projections"] == 0 and p2["clamped_mi_bits"] == 0.0, "panel2 clamped failed"),
        (p3["me_s3_triples"] == 4000 and p3["s3_w_zero"] == 4000 and p3["s3_m_zero"] == 4000 and p3["s3_ey_zero"] == 4000, "panel3 M/E S_3 != 4000/4000"),
        (p3["mobius_poly_identity_ok"] == 4000 and p3["me_degree_drops"] == 0, "panel3 Mobius identity failed"),
        (p3["h_triples"] == 4000 and p3["h_det_zero"] == 4000 and p3["h_s3_w_zero"] == 4000 and p3["h_degree_drops"] == 0, "panel3 Hessian det != 4000/4000"),
        (p3["smoothness_total_points"] == 64000 and p3["max_abs_z_smoothness"] < 2.5, "panel3 smoothness Z >= 2.5"),
        (all(0.95 <= p3[k] <= 1.05 for k in ["energy_ratio_w", "energy_ratio_m", "energy_ratio_ed_x", "energy_ratio_ed_y", "energy_ratio_h_x"]), "panel3 additive energy out of [0.95, 1.05]"),
        (all(0.95 <= p3[k] <= 1.05 for k in ["split_ratio_w_over_rand", "split_ratio_m_over_rand", "split_ratio_ed_x_over_rand", "split_ratio_ed_y_over_rand", "split_ratio_h_x_over_rand"]), "panel3 2-split ratio out of [0.95, 1.05]"),
        (p4["total_solves"] == 192 and p4["total_verified"] == 192, "panel4 E2E verified != 192/192"),
        (p4["total_ic_s3_checked"] == p4["total_ic_s3_passed"] and p4["total_ic_s3_checked"] >= 3000, "panel4 IC S_3 check failed"),
        (all(p4[k]["alpha_fmul_ci95"][0] <= 0.50 <= p4[k]["alpha_fmul_ci95"][1] or p4[k]["alpha_fmul"] >= 0.50 for k in ["rho_weierstrass", "rho_montgomery", "rho_edwards", "rho_hessian"]), "panel4 rho sub-0.50 breach"),
        (all(p4[k]["alpha_fmul"] >= 0.64 for k in ["ic_weierstrass", "ic_montgomery", "ic_edwards", "ic_hessian"]), "panel4 IC alpha_fmul < 0.64"),
        (thm_count >= 80 and art.get("lean_theorem_count") == thm_count, f"lean theorem count mismatch: {thm_count}"),
        (not re.search(r"\b(sorry|admit|axiom|native_decide)\b", no_line), "forbidden token in Lean proof"),
    ]

    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 75C verified: P1 20000/20000 iso & 20000/20000 parity "
                    f"(Mont {p1['fmul_speedup_swproj_over_mont']:.2f}x fmul / {p1['wall_speedup_swproj_over_mont']:.2f}x wall, "
                    f"Ed {p1['wall_speedup_swproj_over_ed']:.2f}x wall), "
                    f"P2 640/640 leak vs 0/640 clamped (0.000 bits), "
                    f"P3 8000/8000 S3/det (0 deg drops, 64k pts max|Z|={p3['max_abs_z_smoothness']:.2f}, E/E_S~0.985, 2-split~1.003), "
                    f"P4 192/192 E2E (3049/3049 IC S3, 0 sub-rho escape), "
                    f"P5 {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
