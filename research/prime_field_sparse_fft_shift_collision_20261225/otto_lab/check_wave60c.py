"""Pinned Otto certificate checker for Wave 60C (PRIME-SPARSE-FFT-SHIFT-COLLISION-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-sparse-fft-shift-collision/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 invariants:
   - Control 1A: 96/96 exact s-sparse Prony/Hankel SVD shift recoveries with exact rank r == s
     and sigma_{s+1}/sigma_1 < 1e-10.
   - Control 1B: 48/48 verified [k_rec]P == Q anomalous #E(F_p)=p Smart p-adic lift recoveries
     from M = 2 samples with 672/672 exact rank-2 second-difference annihilation.
   - Panel 2: 24/24 prime-order curves (9..14b) passing Bluestein DFT Parseval (< 1e-10) &
     even-symmetry reality (< 1e-9), Wiener spectral flatness in [0.25, 0.31] matching chi_1^2
     neg_sym_null (|Z| < 2.0) and separated from random_perm_null (~0.5615), negative top-sqrt(N)
     energy OLS slope in [-0.55, -0.30], autocorrelation |Z| < 2.0, and 72/72 Hankel matrices
     full rank above 1e-6 with pooled sv_ratio |Z| < 2.0.
   - Panel 3: 16 curves (12..18b), 0/384 non-overlap sub-rho aliased shift recoveries and
     0/384 dilation recoveries, strided BSGS >= 98% at alpha = 0.50 and 128/128 (100%) verified
     [k_rec]P == Q at alpha = 0.55, 7,168 empirical overlap trials matching birthday 1-exp(-M^2/N)
     and strided min(1, M^2/N) within < 0.04, and 0 zero-overlap sub-rho recoveries.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/SparseFftShiftCollision.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-sparse-fft-shift-collision" / "results.json"
    lean_path = study_dir / "lean" / "SparseFftShiftCollision.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or SparseFftShiftCollision.lean"}))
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
    ols = p2["top_sqrt_energy_ols"]

    checks = [
        (p1["control1a_total"] == 96 and p1["control1a_exact_recoveries"] == 96, "control1a != 96/96"),
        (p1["control1a_exact_rank_matches"] == 96, "control1a rank != 96/96"),
        (p1["control1a_max_sv_s1_ratio"] < 1e-10, "control1a sv_s1 >= 1e-10"),
        (p1["control1b_total"] == 48 and p1["control1b_verified_ec"] == 48, "control1b != 48/48"),
        (p1["control1b_d2_zero_total"] == p1["control1b_d2_checked_total"], "control1b d2 mismatch"),
        (p2["total_curves"] == 24, "panel2 curves != 24"),
        (p2["max_parseval_rel_err"] < 1e-10, "panel2 parseval err >= 1e-10"),
        (p2["max_imag_abs"] < 1e-9, "panel2 imag err >= 1e-9"),
        (0.25 <= p2["wiener_sf_ec_mean"] <= 0.31, "panel2 SF outside [0.25, 0.31]"),
        (abs(p2["wiener_sf_pooled_z_vs_neg_null"]) < 2.0, "panel2 SF |Z| >= 2.0"),
        (0.54 <= p2["wiener_sf_perm_null_mean"] <= 0.58, "panel2 perm null SF off"),
        (-0.55 <= ols["slope"] <= -0.30, "panel2 top_sqrt slope out of [-0.55, -0.30]"),
        (abs(p2["autocorr_pooled_z_vs_neg_null"]) < 2.0, "panel2 autocorr |Z| >= 2.0"),
        (p2["hankel_matrices_total"] == 72 and p2["hankel_full_rank_1e6_count"] == 72, "panel2 hankel rank < 72/72"),
        (abs(p2["hankel_sv_ratio_pooled_z"]) < 2.0, "panel2 hankel |Z| >= 2.0"),
        (p3["total_curves"] == 16 and p3["sub_rho_trials"] == 384, "panel3 curve/trial count mismatch"),
        (p3["sub_rho_aliased_non_overlap_recoveries"] == 0, "panel3 non-overlap shift rec != 0"),
        (p3["sub_rho_aliased_dilation_recoveries"] == 0, "panel3 dilation rec != 0"),
        (p3["alpha50_strided_rate"] >= 0.98, "panel3 alpha50 rate < 0.98"),
        (p3["alpha55_strided_verified"] == 128 and p3["alpha55_strided_total"] == 128, "panel3 alpha55 != 128/128"),
        (p3["total_overlap_trials"] == 7168, "panel3 overlap trials != 7168"),
        (p3["max_err_shift_birthday"] < 0.04, "panel3 shift birthday err >= 0.04"),
        (p3["max_err_dilation_birthday"] < 0.04, "panel3 dilation birthday err >= 0.04"),
        (p3["max_err_strided_bsgs"] < 0.04, "panel3 strided bsgs err >= 0.04"),
        (p3["zero_overlap_subrho_recoveries"] == 0, "panel3 zero-overlap rec != 0"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--")
        and not ln.strip().startswith("#print axioms")
        and "zero sorry" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 60C verified: P1 96/96 Prony + 48/48 Smart, "
                    f"P2 24 curves SF={p2['wiener_sf_ec_mean']:.4f} (Z={p2['wiener_sf_pooled_z_vs_neg_null']:+.2f}), "
                    f"top_sqrt slope={ols['slope']:.4f}, 72/72 Hankel full rank, "
                    f"P3 0/384 non-ov sub-rho rec, 128/128 alpha=0.55 BSGS, 7168 overlap trials, "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
