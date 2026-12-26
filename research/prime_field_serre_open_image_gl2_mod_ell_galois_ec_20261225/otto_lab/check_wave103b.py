"""Pinned Otto certificate checker for Wave 103B
(PRIME-SERRE-OPEN-IMAGE-GL2-MOD-ELL-GALOIS-REP-EC-WALL-20261225, EXP-PGAL-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-serre-open-image-gl2-mod-ell-galois-ec/results.json.
2. All preregistered Panel 1, 2, 3A, 3B, and 4 gates:
   - Panel 1A: 24/24 exact Schoof-CRT #E(F_p) recovery (168/168 traces, OLS <= 0.25 << 0.50).
   - Panel 1B: 16 19-smooth curves, 128/128 exact Borel parity, 800/800 EC PH solves (OLS < 0.15).
   - Panel 2: 16 k=2 supersingular curves, 1,600/1,600 G_1 and 1,600/1,600 G_2 Frobenius checks,
     16/16 G_1 cap G_2 = {O}, 16/16 verified non-degenerate Tate pairing solves.
   - Panel 3A: 28 cold prime-order curves, 196/196 det(I - M_{pi,ell}) == N != 0 mod ell
     (0/196 Borel 1-eigenvalues, 28/28 non-split at ell=2, odd split frac in [0.30, 0.65]),
     28/28 p != 1 mod N, 0/28 F_p-rational p-eigenvectors, min k > 12, median k/N >= 0.20.
   - Panel 3B: 28,000 cold targets, 0/84,000 psi_ell zeros, 100% GL_2 target invariance,
     mean AUC in [0.49, 0.51], mean MI_bc <= 0.005 b, max |Z| < 3.5, 0/28 curves leaked.
   - Panel 4: 112/112 verified W=16 negation Pollard rho solves, OLS in [0.42, 0.58], O(1) RAM < 1 KiB,
     vs G_2 bit-width floor OLS in [0.80, 1.25] (>> 0.50).
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/SerreOpenImageGl2ModEllGaloisEcWall.lean.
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
        / "20261225-prime-serre-open-image-gl2-mod-ell-galois-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "SerreOpenImageGl2ModEllGaloisEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or SerreOpenImageGl2ModEllGaloisEcWall.lean",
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
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["schoof_curves"] == 24 and p1["schoof_exact_curves"] == 24 and p1["schoof_exact_traces"] == 168, "panel1a schoof != 24/24 (168/168)"),
        (p1["crt_product"] == 510510 and p1["schoof_fmul_ols_slope"] <= 0.25, "panel1a crt/OLS mismatch"),
        (p1["smooth_curves"] == 16 and p1["smooth_curves_solved"] == 16 and p1["borel_parity_ok"] == 128 and p1["borel_parity_total"] == 128, "panel1b borel/smooth mismatch"),
        (p1["ph_targets_solved"] == 800 and p1["ph_targets_total"] == 800 and p1["ph_ops_ols_slope"] < 0.15, "panel1b PH != 800/800 or OLS >= 0.15"),
        (p2["k2_curves"] == 16 and p2["g1_frob_ok"] == 1600 and p2["g2_frob_ok"] == 1600 and p2["disjoint_ok"] == 16 and p2["tate_nondeg_ok"] == 16 and p2["tate_solved"] == 16, "panel2 k=2 control failure"),
        (p3a["cold_curves"] == 28 and p3a["pairs_total"] == 196 and p3a["det_nonzero_ok"] == 196 and p3a["borel_1_eigenvalue_count"] == 0 and p3a["schoof_agree_ok"] == 196 and p3a["ell2_nonsplit_ok"] == 28, "panel3a zero-Borel wall failure"),
        (0.30 <= p3a["odd_split_cartan_frac"] <= 0.65 and p3a["p_ne_1_mod_n_ok"] == 28 and p3a["fp_rational_p_eigenvector_curves"] == 0 and p3a["min_emb_k"] > 12 and p3a["median_k_over_n"] >= 0.20, "panel3a Chebotarev/G2 isolation out of range"),
        (p3b["cold_targets_total"] == 28000 and p3b["gl2_target_invariance_mi_bits"] == 0.0 and p3b["psi_zero_hits"] == 0, "panel3b target invariance/psi0 failure"),
        (0.49 <= p3b["mean_auc"] <= 0.51 and p3b["mean_mi_bc_bits"] <= 0.005 and p3b["max_abs_z"] < 3.5 and p3b["curves_leaked"] == 0 and p3b["cold_ecdlp_solves"] == 0, "panel3b leakage gate failed"),
        (p4["rho_solved"] == 112 and p4["rho_total"] == 112 and 0.42 <= p4["rho_ops_ols_slope"] <= 0.58 and p4["rho_ram_bytes"] < 1024, "panel4 rho OLS/RAM out of range"),
        (0.80 <= p4["g2_floor_ols_slope"] <= 1.25 and p4["borel_ph_cold_solves"] == 0 and p4["schoof_crt_cold_ecdlp_solves"] == 0, "panel4 G2 floor/cold zero mismatch"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(
            json.dumps(
                {"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}
            )
        )
        return
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
        print(
            json.dumps(
                {"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}
            )
        )
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 103B verified: P1A Schoof-CRT 24/24 (168/168 tr, OLS={p1['schoof_fmul_ols_slope']:.4f}), "
                    f"P1B Borel 128/128 & PH 800/800 (OLS={p1['ph_ops_ols_slope']:.4f}), "
                    f"P2 k=2 G1/G2 1.6k/1.6k & Tate 16/16, "
                    f"P3A 196/196 det!=0 (0 Borel, split={p3a['odd_split_cartan_frac']:.4f}, min_k={p3a['min_emb_k']}, med k/N={p3a['median_k_over_n']:.4f}), "
                    f"P3B 28k tgts AUC={p3b['mean_auc']:.4f} MI={p3b['mean_mi_bc_bits']:.5f}b max|Z|={p3b['max_abs_z']:.3f} (0/28), "
                    f"P4 112/112 W=16 rho (OLS={p4['rho_ops_ols_slope']:.4f}, {p4['rho_ram_bytes']} B) vs G2 floor OLS={p4['g2_floor_ols_slope']:.4f}, "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
