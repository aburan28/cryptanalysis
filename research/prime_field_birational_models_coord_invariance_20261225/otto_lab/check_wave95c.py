"""Pinned Otto certificate checker for Wave 95C
(PRIME-BIRATIONAL-MODELS-MONTGOMERY-EDWARDS-HESSIAN-INVARIANCE-20261225 / EXP-PMED-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-birational-models-coord-invariance/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 24 curves (12 4*N + 12 3*N), 24,000/24,000 exact round-trip & homomorphism parity.
   - Panel 2: 12,000/12,000 k mod 2 & k mod 4 recovery (4*N), 12,000/12,000 k mod 3 recovery (3*N).
   - Panel 3A: 0/28 cold prime-order curves admissible for Montgomery, Edwards, or Hessian;
     12/12 positive contrast 2-torsion and 12/12 3-torsion.
   - Panel 3B: 16/16 4*N curves across all 4 models + 64/64 Mobius saturate LC/N in [0.47, 0.53],
     OLS slope in [0.95, 1.05], R^2 > 0.999, with 16/16 F_p* multiplicative positive controls at LC == 1.
   - Panel 3C: 24,000 subgroup + 14,000 cold targets with AUC in [0.48, 0.52] across all models.
   - Panel 4: 704/704 verified live W=16 Pollard rho solves across all 4 models with OLS slopes
     in [0.44, 0.56] and 0/28 cold probes beating rho.
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/BirationalModelsCoordInvarianceEcWall.lean.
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
        / "20261225-prime-birational-models-coord-invariance"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "BirationalModelsCoordInvarianceEcWall.lean"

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
    p3b = d["panel3b_summary"]
    p3c = d["panel3c_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["total_curves"] == 24 and p1["total_points"] == 24000, "panel1 counts mismatch"),
        (p1["total_roundtrip_ok"] == 24000 and p1["total_hom_ok"] == 24000, "panel1 RT/hom != 24000"),
        (p2["mont_ed_k_mod2_ok"] == 12000 and p2["mont_ed_k_mod4_ok"] == 12000, "panel2 mod4 != 12000"),
        (p2["hessian_k_mod3_ok"] == 12000, "panel2 mod3 != 12000"),
        (p3a["cold_prime_curves"] == 28, "panel3a cold_prime_curves != 28"),
        (
            p3a["cold_montgomery_admissible"] == 0
            and p3a["cold_edwards_admissible"] == 0
            and p3a["cold_hessian_admissible"] == 0,
            "panel3a cold curve admitted cofactor model",
        ),
        (
            p3a["pos_mont_ed_have_2tors"] == 12 and p3a["pos_hessian_have_3tors"] == 12,
            "panel3a positive torsion contrast failed",
        ),
        (p3b["bm_curves"] == 16 and p3b["mobius_series"] == 64, "panel3b counts mismatch"),
        (p3b["mul_pos_ctrl_lc1_count"] == 16, "panel3b F_p* BM control failed"),
        (
            all(
                0.47 <= p3b[k] <= 0.53
                for k in (
                    "mean_lc_over_n_w",
                    "mean_lc_over_n_m",
                    "mean_lc_over_n_ed_x",
                    "mean_lc_over_n_ed_y",
                    "mean_lc_over_n_mobius",
                )
            ),
            "panel3b LC/N out of [0.47, 0.53]",
        ),
        (
            all(
                0.95 <= p3b[s] <= 1.05 and p3b[r] > 0.999
                for s, r in (
                    ("ols_slope_w", "ols_r2_w"),
                    ("ols_slope_m", "ols_r2_m"),
                    ("ols_slope_ed_x", "ols_r2_ed_x"),
                    ("ols_slope_ed_y", "ols_r2_ed_y"),
                    ("ols_slope_mobius", "ols_r2_mobius"),
                )
            ),
            "panel3b OLS/R^2 out of bounds",
        ),
        (p3c["subgroup_targets_total"] == 24000 and p3c["cold_targets_total"] == 14000, "panel3c counts"),
        (
            all(
                0.48 <= p3c[k] <= 0.52
                for k in (
                    "me_mean_auc_w",
                    "me_mean_auc_m",
                    "me_mean_auc_ed_x",
                    "me_mean_auc_ed_y",
                    "hess_mean_auc_w",
                    "hess_mean_auc_hx",
                    "hess_mean_auc_hy",
                    "cold_mean_auc_w",
                    "cold_mean_auc_mobius",
                )
            ),
            "panel3c AUC outside [0.48, 0.52]",
        ),
        (p4["total_rho_solves"] == 704 and p4["total_rho_verified"] == 704, "panel4 rho != 704/704"),
        (
            all(
                0.44 <= p4[k] <= 0.56
                for k in (
                    "me_rho_ols_w",
                    "me_rho_ols_m",
                    "me_rho_ols_ed",
                    "hess_rho_ols_w",
                    "hess_rho_ols_h",
                    "cold_rho_ols_w",
                )
            ),
            "panel4 rho OLS outside [0.44, 0.56]",
        ),
        (p4["cold_probes_beat_rho"] == 0, "panel4 cold_probes_beat_rho != 0"),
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
        and "native_decide" not in ln.split("--")[0] or "native_decide" in ln
    ]
    # Strip block comments and line comments before checking forbidden tokens
    stripped = re.sub(r"/-.*?-/", "", lean_text, flags=re.S)
    stripped = re.sub(r"--.*", "", stripped)
    if re.search(r"\b(sorry|axiom|native_decide)\b", stripped):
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
                    f"Wave 95C verified: P1 24000/24000 RT/hom, P2 12000/12000 mod4 + 12000/12000 mod3, "
                    f"P3A 0/28 cold admissible, P3B 16/16 + 64/64 Mobius LC/N={p3b['mean_lc_over_n_w']:.4f} "
                    f"(R^2={p3b['ols_r2_w']:.6f}), P3C 24k+14k invariant, P4 704/704 rho locked at "
                    f"Theta(sqrt(N)) (0/28 cold beat rho), {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
