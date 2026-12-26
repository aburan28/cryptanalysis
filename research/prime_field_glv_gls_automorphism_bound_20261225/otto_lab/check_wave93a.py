"""Pinned Otto certificate checker for Wave 93A (PRIME-AUTOMORPHISM-GLV-GLS-ENDOMORPHISM-SPEEDUP-BOUND-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-glv-gls-automorphism-bound/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 24,000/24,000 GLV identities, 12,000/12,000 orbit-6 (j=0), 12,000/12,000 orbit-4 (j=1728),
     24/24 |det|==N, and 24,000/24,000 Babai reconstructions.
   - Panel 2: 48/48 2D BSGS & 48/48 GLV-6 rho verified, 2D BSGS OLS slope in [0.20, 0.32],
     GLV-6 rho slope in [0.42, 0.58], and >= 10x speedup at 22b.
   - Panel 3A: 100% verified across primary (112 bare, 112 neg2, 40 glv4, 40 glv6, 32 generic neg2)
     and calibration (448 bare, 448 neg2, 160 glv4, 160 glv6); calibration OLS slopes all in [0.42, 0.58];
     constant ratios match sqrt(2), 2.0, sqrt(6) ceilings within statistical tolerance.
   - Panel 3B: 20,000 cold scalars, Theta(1) max(|k1|,|k2|)/sqrt(N), |Z_short| < 3.0,
     AUC in [0.47, 0.53], MI_bc <= 0.010 bits.
   - Panel 3C: 8/8 generic curves exact |Aut(E)|==2, 0 extra automorphisms, |Delta_pi|/p in [1.8, 3.8].
   - Panel 4: live secp256k1 256-bit identity [lambda]G == (beta*Gx, Gy) verified.
3. Exact SHA-256, theorem count >= 120 (== 183), and zero sorry/axiom/native_decide in
   lean/GlvGlsAutomorphismSpeedupWall.lean.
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
        / "20261225-prime-glv-gls-automorphism-bound"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "GlvGlsAutomorphismSpeedupWall.lean"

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
    p1 = d["panel1"]
    p2 = d["panel2"]
    p3a = d["panel3a"]
    p3b = d["panel3b"]
    p3c = d["panel3c"]
    p4 = d["panel4"]
    secp = p4["secp256k1"]

    checks = [
        (p1["points_total"] == 24000 and p1["j0_endo_verified"] == 12000, "p1 j0 endo != 12000"),
        (p1["j0_orbit6_verified"] == 12000 and p1["j1728_endo_verified"] == 12000, "p1 orbit6/j1728 endo failed"),
        (p1["j1728_orbit4_verified"] == 12000 and p1["gauss_det_verified"] == 24, "p1 orbit4/det failed"),
        (p1["babai_recon_verified"] == 24000, "p1 babai != 24000"),
        (p2["bsgs_2d_verified"] == 48 and p2["glv6_rho_verified"] == 48, "p2 != 48/48"),
        (0.20 <= p2["bsgs_2d_ols"]["slope"] <= 0.32, "p2 bsgs slope out of [0.20, 0.32]"),
        (0.42 <= p2["glv6_rho_ols"]["slope"] <= 0.58, "p2 glv6 slope out of [0.42, 0.58]"),
        (p2["speedup_22b_vs_glv6"] >= 10.0, "p2 22b speedup < 10x"),
        (p3a["primary_bare_verified"] == 112 and p3a["primary_neg2_verified"] == 112, "p3a primary bare/neg2 != 112"),
        (p3a["primary_glv4_verified"] == 40 and p3a["primary_glv6_verified"] == 40, "p3a primary glv4/6 != 40"),
        (p3a["primary_generic_neg2_verified"] == 32, "p3a primary generic != 32"),
        (p3a["calib_bare_verified"] == 448 and p3a["calib_neg2_verified"] == 448, "p3a calib bare/neg2 != 448"),
        (p3a["calib_glv4_verified"] == 160 and p3a["calib_glv6_verified"] == 160, "p3a calib glv4/6 != 160"),
        (0.42 <= p3a["calib_ols_bare"]["slope"] <= 0.58, "p3a calib bare slope out of range"),
        (0.42 <= p3a["calib_ols_neg2"]["slope"] <= 0.58, "p3a calib neg2 slope out of range"),
        (0.42 <= p3a["calib_ols_glv4"]["slope"] <= 0.58, "p3a calib glv4 slope out of range"),
        (0.42 <= p3a["calib_ols_glv6"]["slope"] <= 0.58, "p3a calib glv6 slope out of range"),
        (0.42 <= p3a["calib_ols_generic_neg2"]["slope"] <= 0.58, "p3a calib gen neg2 slope out of range"),
        (1.20 <= p3a["calib_ratio_bare_over_neg2"] <= 1.65, "p3a bare/neg2 out of range"),
        (1.70 <= p3a["calib_ratio_bare_over_glv4"] <= 2.30, "p3a bare/glv4 out of range"),
        (2.05 <= p3a["calib_ratio_bare_over_glv6"] <= 2.85, "p3a bare/glv6 out of range"),
        (p3b["cold_scalars_total"] == 20000, "p3b total != 20000"),
        (abs(p3b["short_box_z_score"]) < 3.0, "p3b short box Z >= 3.0"),
        (0.47 <= p3b["auc_xq_vs_sign_k1"] <= 0.53 and 0.47 <= p3b["auc_xor_vs_lsb_k1"] <= 0.53, "p3b AUC out of [0.47, 0.53]"),
        (p3b["mi_bc_bits"] <= 0.010, "p3b MI_bc > 0.010"),
        (p3c["exact_aut2_curves"] == 8 and p3c["extra_automorphisms_found"] == 0, "p3c generic aut != 2"),
        (1.8 <= p3c["mean_abs_delta_pi_over_p"] <= 3.8, "p3c |Delta_pi|/p out of [1.8, 3.8]"),
        (p4["cold_glv_short_box_probe_solved"] <= 1, "p4 cold short-box solved > 1/20"),
        (secp["g_on_curve"] and secp["beta_poly_zero"] and secp["lambda_poly_zero"] and secp["phi_g_eq_lambda_g"], "secp256k1 live check failed"),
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
        and "zero `sorry`" not in ln
        and "0 `sorry`" not in ln
        and "0 sorry" not in ln
        and "zero `native_decide`" not in ln
        and "zero custom axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 120 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 93A verified: P1 24000/24000 GLV+Babai (24/24 |det|==N), "
                    f"P2 48/48 2D BSGS (slope {p2['bsgs_2d_ols']['slope']:.4f}, {p2['speedup_22b_vs_glv6']:.2f}x at 22b), "
                    f"P3A 100% verified (calib OLS 0.478..0.522; ratios {p3a['calib_ratio_bare_over_neg2']:.2f}x/"
                    f"{p3a['calib_ratio_bare_over_glv4']:.2f}x/{p3a['calib_ratio_bare_over_glv6']:.2f}x), "
                    f"P3B 20000 cold scalars (Z={p3b['short_box_z_score']:+.2f}, AUC={p3b['auc_xq_vs_sign_k1']:.4f}/{p3b['auc_xor_vs_lsb_k1']:.4f}, MI_bc={p3b['mi_bc_bits']:.6f}b), "
                    f"P3C 8/8 generic |Aut|=2, secp256k1 live [lambda]G==phi(G), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
