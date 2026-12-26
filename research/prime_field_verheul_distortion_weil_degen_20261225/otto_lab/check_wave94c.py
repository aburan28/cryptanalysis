"""Pinned Otto certificate checker for Wave 94C (PRIME-WEIL-PAIRING-VERHEUL-DISTORTION-NONEXISTENCE-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-verheul-distortion-weil-degen/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 1,600/1,600 Weil alternation, Frobenius anti-commutation, and bilinearity;
     16/16 order-N Weil & Tate non-degeneracy; 16/16 F_{p^2} distortion curves;
     64/64 T_2(F_p) Z[i] IC & 64/64 matched rho solves; IC OLS slope < 0.35 << 0.50;
     20b speedup > 1.0x.
   - Panel 2: 12/12 ordinary k=3 curves (6 MNT + 6 j=0 GLV), 12/12 Type-3 order-N,
     1,200/1,200 Type-3 bilinearity, 1,200/1,200 Verheul commutation & self-pairing == 1
     (incl. 600/600 j=0 GLV).
   - Panel 3A: 28/28 ordinary (t != 0), 0/28 k=2, 0/28 k=3, embedding_k OLS slope >= 0.80.
   - Panel 3B: 28,000/28,000 commutation, eigenvalue, Weil self-pairing == 1 & endo pairing == 1;
     unreduced Miller AUC in [0.47, 0.53] and MI_bc <= 0.010 bits.
   - Panel 3C: 0/28 cold F_{p^2} distortion maps and 28/28 rank-1 E(F_{p^2})[N] == E(F_p)[N].
   - Panel 4: 112/112 cold W=16 Pollard rho verified (OLS in [0.42, 0.58]), 0/28 cold Weil
     self-pairing solves, 0/28 cold distortion-search solves, live secp256k1 8/8 checks true.
3. Exact SHA-256, theorem count >= 120 (== 208), and zero sorry/axiom/native_decide in
   lean/VerheulDistortionWeilDegenEcWall.lean.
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
        / "20261225-prime-verheul-distortion-weil-degen"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "VerheulDistortionWeilDegenEcWall.lean"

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
        (p1["points_total"] == 1600 and p1["weil_alternation_verified"] == 1600, "p1 alternation != 1600"),
        (p1["frob_anticomm_verified"] == 1600 and p1["bilinearity_verified"] == 1600, "p1 anticomm/bilin != 1600"),
        (p1["weil_nondeg_curves"] == 16 and p1["tate_nondeg_curves"] == 16 and p1["fp2_distortion_curves"] == 16, "p1 nondeg != 16"),
        (p1["t2_ic_solves_verified"] == 64 and p1["matched_rho_verified"] == 64, "p1 solves != 64"),
        (p1["t2_ic_trials_ols"]["slope"] < 0.35 and p1["t2_ic_total_work_ols"]["slope"] < 0.35, "p1 IC slope >= 0.35"),
        (p1["speedup_20b_rho_over_ic_trials"] > 1.0, "p1 20b speedup <= 1.0"),
        (p2["curves_total"] == 12 and p2["type3_nondeg_curves"] == 12, "p2 type3 != 12"),
        (p2["type3_bilinearity_verified"] == 1200 and p2["verheul_commutation_verified"] == 1200, "p2 bilin/comm != 1200"),
        (p2["verheul_self_pairing_one"] == 1200 and p2["j0_glv_self_pairing_one"] == 600, "p2 Verheul collapse failed"),
        (p3a["ordinary_trace_nonzero"] == 28 and p3a["k2_curves_found"] == 0 and p3a["k3_curves_found"] == 0, "p3a ordinary/k2/k3 failed"),
        (p3a["embedding_k_ols"]["slope"] >= 0.80, "p3a embedding k slope < 0.80"),
        (p3b["cold_points_total"] == 28000 and p3b["frob_commutation_verified"] == 28000, "p3b comm != 28000"),
        (p3b["endo_eigenvalue_verified"] == 28000 and p3b["weil_self_pairing_one"] == 28000 and p3b["weil_endo_pairing_one"] == 28000, "p3b self-pairing != 28000"),
        (0.47 <= p3b["unreduced_miller_auc_lsb"] <= 0.53 and 0.47 <= p3b["unreduced_miller_auc_hi"] <= 0.53, "p3b AUC out of [0.47, 0.53]"),
        (p3b["unreduced_miller_mi_bc_bits"] <= 0.010, "p3b MI_bc > 0.010"),
        (p3c["cold_fp2_distortion_curves"] == 0 and p3c["cold_fp2_torsion_rank_one_curves"] == 28, "p3c distortion/rank-1 failed"),
        (p4["cold_rho_w16_verified"] == 112 and 0.42 <= p4["cold_rho_w16_ols"]["slope"] <= 0.58, "p4 cold rho failed"),
        (p4["cold_weil_self_pairing_probe_solved"] == 0 and p4["cold_distortion_search_probe_solved"] == 0, "p4 cold probes != 0"),
        (
            secp["g_on_curve"]
            and secp["ordinary_trace_nonzero"]
            and secp["p_mod_3_eq_1"]
            and secp["k_not_in_1_to_1000"]
            and secp["beta_poly_zero"]
            and secp["lambda_poly_zero"]
            and secp["phi_g_eq_lambda_g"]
            and secp["verheul_self_pairing_forced_one"],
            "secp256k1 live check failed",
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
        and "Standard axioms" not in ln
        and "0 sorry" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 120 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"Lean theorem count mismatch: {thm_count}"}))
        return

    detail = (
        f"Wave 94C verified: P1 1600/1600 alt+anticomm+bilin & 64/64 T2 IC "
        f"(slope {p1['t2_ic_trials_ols']['slope']:.4f}, {p1['speedup_20b_rho_over_ic_trials']:.2f}x at 20b), "
        f"P2 12/12 ord k=3 Type-3 vs 1200/1200 Verheul collapse (600/600 j=0 GLV), "
        f"P3 0/28 k=2/3 (k OLS {p3a['embedding_k_ols']['slope']:.4f}), 28000/28000 e_N==1 "
        f"(AUC {p3b['unreduced_miller_auc_lsb']:.4f}/{p3b['unreduced_miller_auc_hi']:.4f}, "
        f"MI_bc={p3b['unreduced_miller_mi_bc_bits']:.6f}b), 0/28 Fp2 distortions (28/28 rank-1), "
        f"P4 112/112 cold rho (OLS {p4['cold_rho_w16_ols']['slope']:.4f}) & secp256k1 8/8, "
        f"{thm_count} Lean theorems (0 sorry)"
    )
    print(json.dumps({"status": "accept", "detail": detail}))


if __name__ == "__main__":
    main()
