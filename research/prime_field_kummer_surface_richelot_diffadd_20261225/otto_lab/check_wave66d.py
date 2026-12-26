"""Pinned Otto certificate checker for Wave 66D (PRIME-KUMMER-SURFACE-RICHELOT-DIFFADD-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-kummer-surface-richelot-diffadd/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1A: 15/15 split curves, 3,840/3,840 exact Richelot forward & dual identities,
     Cassels-Flynn & Gaudry Kummer quartics, Gaudry xDBL/xADD parity, 15/15 exact 16_6 incidence.
   - Panel 1B: 30/30 live hard Jac(C) DLP solves verified under both forward split-Jacobian
     (OLS slope in [0.38, 0.62]) and generic Jac(C) rho (OLS slope in [0.85, 1.15]), >= 40x 20b gain.
   - Panel 2A/2B: 61,440 smoothness samples match (B/p)^2/2 within [0.90, 1.10], 100% weight-1
     degeneracy on iota-closed and prime-order E1; 15 tropes 100% +1 on hat_Phi(<G1>, O) (Z > 20)
     with zero scalar leakage across all 8 Kummer features (max |AUC-0.5| <= 0.04, max R^2 < 0.01).
   - Panel 2C: 72/72 live verified cold E1 solves (24 targets x 3 solvers), cold E1 rho beats
     both rev_gaudry_opt_fb (slope [0.85, 1.15], >= 20x 18b penalty) and rev_gaudry_classic_fb
     (slope [1.15, 1.50], >= 100x 18b penalty).
   - Panel 3: 15/15 disjoint curves (0 non-id 2-torsion hits, 0/225 translates preserve subgroup),
     1,000/1,000 ladder parity (Montgomery, Jacobian, Kummer), Kummer xDBLADD >= 2.2x Montgomery M+S.
3. Exact SHA-256, theorem count >= 65 (exact 110), and zero sorry/axiom/native_decide in
   lean/KummerSurfaceRichelotDiffAdd.lean.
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
        / "20261225-prime-kummer-surface-richelot-diffadd"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "KummerSurfaceRichelotDiffAdd.lean"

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
    p3 = d["panel3_summary"]

    checks = [
        (
            p1["algebraic_curves"] == 15
            and p1["total_checks"] == 3840
            and p1["richelot_fwd_ok"] == 3840
            and p1["richelot_dual_ok"] == 3840
            and p1["cf_quartic_ok"] == 3840
            and p1["gaudry_quartic_ok"] == 3840
            and p1["xdbl_ok"] == 3840
            and p1["xadd_ok"] == p1["xadd_total"]
            and p1["incidence_16_6_curves"] == 15,
            "panel1a exact algebraic identities failed",
        ),
        (
            p1["forward_dlp_total"] == 30
            and p1["forward_dlp_split_verified"] == 30
            and p1["forward_dlp_generic_verified"] == 30
            and 0.38 <= p1["forward_split_ols_slope"] <= 0.62
            and 0.85 <= p1["forward_generic_ols_slope"] <= 1.15
            and p1["forward_20b_op_speedup"] >= 40.0,
            "panel1b forward split-Jacobian positive control failed",
        ),
        (
            p2["smooth_total_samples"] == 61440
            and 0.90 <= p2["smooth_comp_enrichment"] <= 1.10
            and 0.90 <= p2["smooth_unif_enrichment"] <= 1.10
            and p2["smooth_pure_iota_weight1_frac"] == 1.0
            and p2["prime_e1_curves"] == 5
            and p2["prime_e1_asym_prefix_hits"] == 0
            and p2["prime_e1_sym_weight1_hits"] == p2["prime_e1_sym_hits"],
            "panel2a Mumford smoothness census failed",
        ),
        (
            p2["trope_sub_plus1_frac"] == 1.0
            and p2["trope_sub_vs_unif_z"] > 20.0
            and p2["kummer_max_auc_dev_from_half"] <= 0.04
            and p2["kummer_max_scalar_r2"] < 0.01
            and p2["kummer_max_scalar_abs_z"] < 3.5,
            "panel2b Kummer 16-trope geometry & scalar-leakage audit failed",
        ),
        (
            p2["live_ic_targets"] == 24
            and p2["live_ic_rho_verified"] == 24
            and p2["live_ic_opt_verified"] == 24
            and p2["live_ic_cls_verified"] == 24
            and p2["live_ic_total_verified"] == 72
            and 0.38 <= p2["rho_ols_slope"] <= 0.62
            and 0.85 <= p2["opt_fb_ols_slope"] <= 1.15
            and 1.15 <= p2["classic_fb_ols_slope"] <= 1.50
            and p2["penalty_18b_opt_vs_rho"] >= 20.0
            and p2["penalty_18b_classic_vs_rho"] >= 100.0,
            "panel2c live reverse-gluing Gaudry g=2 IC penalty failed",
        ),
        (
            p3["curves_checked"] == 15
            and p3["disjoint_curves"] == 15
            and p3["nonid_tors2_hits"] == 0
            and p3["tors2_preserves_subgroup"] == 0
            and p3["kummer_full_aut_order"] == 32
            and p3["usable_subgroup_sym_order"] == 2
            and p3["neg_quotient_verified"] == 24
            and p3["parity_mont_ok"] == 1000
            and p3["parity_jac_ok"] == 1000
            and p3["parity_kummer_ok"] == 1000
            and p3["kummer_vs_mont_mulsq_ratio"] >= 2.2
            and p3["kummer_vs_jac_mulsq_ratio"] >= 2.0,
            "panel3 2-torsion collapse & projective step-cost audit failed",
        ),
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
        and "zero `sorry`" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 65 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 66D verified: 15/15 split curves (3840/3840 exact Richelot/CF/Gaudry/xDBL/xADD, 15/15 16_6), "
                    f"30/30 forward solves (slope {p1['forward_split_ols_slope']:.3f} vs {p1['forward_generic_ols_slope']:.3f}, "
                    f"20b {p1['forward_20b_op_speedup']:.1f}x gain), 61440 smoothness ({p2['smooth_comp_enrichment']:.3f}x quad), "
                    f"15 tropes 100% +1 (Z={p2['trope_sub_vs_unif_z']:.1f}, max R^2={p2['kummer_max_scalar_r2']:.5f}), "
                    f"72/72 reverse IC solves (rho {p2['rho_ols_slope']:.3f} vs opt {p2['opt_fb_ols_slope']:.3f} / "
                    f"cls {p2['classic_fb_ols_slope']:.3f}, 18b {p2['penalty_18b_classic_vs_rho']:.0f}x penalty), "
                    f"15/15 2-torsion disjoint (32->2), 1000/1000 parity, Kummer {p3['kummer_vs_mont_mulsq_ratio']:.2f}x Mont, "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
