"""Pinned Otto certificate checker for Wave 86A
(`PRIME-TATE-MODULE-GL2-GALOIS-TORSION-DEGREE-20261225`, `EXP-PGL2-001`).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-tate-module-gl2-torsion-degree/results.json.
2. Exact SHA-256, public theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/TateModuleGl2TorsionDegree.lean.
3. All preregistered Panel 1, Panel 2, Panel 3, and Panel 4 integrity gates:
   - Panel 1: GL_2(F_5) = 480 and GL_2(F_7) = 2016 exact enumeration; Borel 11a1 at ell=5
     has 100.0% split/ramified (0 nonsplit), |Z_ns| > 20 and sqrt(chi2) > 20; CM 32a1 has
     Z_tz > 15 at ell=5 and ell=7; surjective 37a1 & 389a1 pass chi2 (p > 0.01) at ell=5,7.
   - Panel 2: 16/16 supersingular k=2 curves verify Frob_p = [[1,0],[0,p]], 1,600/1,600
     alternating/bilinear/shifted-unshifted Weil pairing checks, 16/16 verified MOV solves
     with OLS < 0.35 << 0.50, and 64/64 verified matched W=16 rho solves.
   - Panel 3: 32/32 cold curves verify N^2 nmid #E(F_p), 0/32 k <= 32, median k/N > 0.20,
     OLS 95% CI covering [0.90, 1.05], 3,200/3,200 exact e_N(G,[k]G) == 1 (0.0 bits MI);
     Borel 11a1 16/16 Velu 5-isogeny j-match & 320/320 equivariance, AUC in [0.493, 0.507],
     MI_bc <= 0.0002 bits across 64,000 samples.
   - Panel 4: 112/112 cold_random, 64/64 borel_11a1, 64/64 surj_37a1 verified W=16 <-1>-rho
     solves, |Welch Z| < 2.0 vs both 37a1 and cold_random, and 32/32 cold F_{p^k}
     representation floor strictly worse than sqrt(N).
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
        / "20261225-prime-tate-module-gl2-torsion-degree"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "TateModuleGl2TorsionDegree.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or TateModuleGl2TorsionDegree.lean",
                }
            )
        )
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}))
        return
    if art.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}))
        return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    bad_tokens = re.findall(r"\b(?:sorry|axiom|native_decide)\b", lean_text)

    d = json.loads(res_path.read_text())
    gl2 = {g["ell"]: g for g in d["panel1_gl2_exact"]}
    p1_ext = {(r["label"], r["ell"]): r for r in d["panel1_rows_ext_4500"]}
    p1_core = {(r["label"], r["ell"]): r for r in d["panel1_rows_core_3500"]}
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    p4 = d["panel4_summary"]

    checks = [
        # Lean 4 checks
        (thm_count >= 105, f"Lean public theorem count {thm_count} < 105"),
        (art.get("lean_theorem_count") == thm_count, "artifact lean_theorem_count mismatch"),
        (len(bad_tokens) == 0, f"Lean contains forbidden tokens: {bad_tokens}"),
        # Panel 1 checks
        (gl2[5]["group_order"] == 480 and gl2[7]["group_order"] == 2016, "GL_2 order mismatch"),
        (p1_core[("11a1", 5)]["good_primes"] >= 450, "core p<=3500 good primes < 450"),
        (
            p1_ext[("11a1", 5)]["nonsplit"] == 0
            and abs(p1_ext[("11a1", 5)]["split_or_ram_frac"] - 1.0) < 1e-12
            and abs(p1_ext[("11a1", 5)]["z_nonsplit"]) > 20.0
            and p1_ext[("11a1", 5)]["sqrt_chi2"] > 20.0,
            "11a1 ell=5 Borel separation check failed",
        ),
        (
            p1_ext[("32a1", 5)]["z_trace_zero"] > 15.0
            and p1_ext[("32a1", 7)]["z_trace_zero"] > 15.0,
            "32a1 CM trace-zero >15 sigma check failed",
        ),
        (
            p1_ext[("37a1", 5)]["chi2_p_val"] > 0.01
            and p1_ext[("37a1", 7)]["chi2_p_val"] > 0.01
            and p1_ext[("389a1", 5)]["chi2_p_val"] > 0.01
            and p1_ext[("389a1", 7)]["chi2_p_val"] > 0.01,
            "37a1/389a1 surjective chi2 pass failed",
        ),
        # Panel 2 checks
        (p2["total_curves"] == 16 and p2["frob_matrix_ok_count"] == 16, "P2 Frob matrix != 16/16"),
        (
            p2["total_pairs_checked"] == 1600
            and p2["total_alt_ok"] == 1600
            and p2["total_bilin_ok"] == 1600
            and p2["total_shifted_unshifted_ok"] == 1600,
            "P2 Weil pairing != 1600/1600",
        ),
        (p2["mov_verified_count"] == 16, "P2 MOV verified != 16/16"),
        (p2["rho_verified_count"] == 64 and p2["rho_total_runs"] == 64, "P2 rho != 64/64"),
        (
            p2["mov_ops_ols"]["slope"] < 0.35 and p2["mov_ops_ols"]["ci95_high"] < 0.50,
            "P2 MOV slope not < 0.35",
        ),
        # Panel 3 checks
        (
            p3["cold_total_curves"] == 32
            and p3["cold_n2_not_div_count"] == 32
            and p3["cold_small_k_count"] == 0,
            "P3A cold torsion-degree count failed",
        ),
        (p3["cold_median_k_over_n"] > 0.20, "P3A median k/N <= 0.20"),
        (
            p3["cold_logk_vs_logn_ols"]["ci95_low"] <= 1.05
            and p3["cold_logk_vs_logn_ols"]["ci95_high"] >= 0.90,
            "P3A log2(k) vs log2(N) OLS CI misses [0.90, 1.05]",
        ),
        (
            p3["self_pairing_total"] == 3200
            and p3["self_pairing_trivial_ok"] == 3200
            and p3["self_pairing_mi_bits"] == 0.0,
            "P3B self-pairing collapse != 3200/3200",
        ),
        (
            p3["borel_11a1_total_curves"] == 16
            and p3["borel_11a1_small_k_count"] == 0
            and p3["borel_velu5_j_match_count"] == 16
            and p3["borel_velu5_equiv_ok"] == p3["borel_velu5_equiv_total"]
            and p3["borel_velu5_equiv_total"] == 320,
            "P3C Borel 11a1 Velu 5-isogeny checks failed",
        ),
        (
            0.493 <= p3["borel_pooled_auc_parity"] <= 0.507
            and 0.493 <= p3["borel_pooled_auc_msb"] <= 0.507
            and p3["borel_pooled_mi_bc_bits"] <= 0.0002,
            "P3C Borel 11a1 leakage gate failed",
        ),
        # Panel 4 checks
        (
            p4["cold_random_verified"] == 112
            and p4["cold_random_total"] == 112
            and p4["borel_11a1_verified"] == 64
            and p4["borel_11a1_total"] == 64
            and p4["surj_37a1_verified"] == 64
            and p4["surj_37a1_total"] == 64,
            "P4 E2E rho verification count mismatch",
        ),
        (
            abs(p4["welch_z_11a1_vs_37a1"]) < 2.0 and abs(p4["welch_z_11a1_vs_cold"]) < 2.0,
            "P4 Welch |Z| >= 2.0",
        ),
        (
            p4["fpk_floor_curves_total"] == 32 and p4["fpk_floor_worse_than_rho_count"] == 32,
            "P4 F_{p^k} representation floor != 32/32",
        ),
    ]

    failed = [msg for ok, msg in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "detail": "; ".join(failed)}))
        return

    detail = (
        f"Wave 86A verified: P1 11a1 ell=5 100% split/ram (Z={p1_ext[('11a1', 5)]['z_nonsplit']:.2f}, "
        f"sqrt(chi2)={p1_ext[('11a1', 5)]['sqrt_chi2']:.2f}) & 32a1 CM (Z=+{p1_ext[('32a1', 5)]['z_trace_zero']:.2f}/"
        f"+{p1_ext[('32a1', 7)]['z_trace_zero']:.2f}); P2 16/16 k=2 MOV OLS={p2['mov_ops_ols']['slope']:.4f} "
        f"vs Rho={p2['rho_walk_ops_ols']['slope']:.4f} (1,600/1,600 pairing); P3 32/32 cold k/N med="
        f"{p3['cold_median_k_over_n']:.4f}, 3,200/3,200 e_N==1 (0.000b MI), 11a1 AUC={p3['borel_pooled_auc_parity']:.5f} "
        f"MI_bc={p3['borel_pooled_mi_bc_bits']:.6f}b; P4 240/240 rho (Welch Z={p4['welch_z_11a1_vs_37a1']:+.3f}/"
        f"{p4['welch_z_11a1_vs_cold']:+.3f}), 32/32 F_pk floor worse; {thm_count} Lean theorems (0 sorry)"
    )
    print(json.dumps({"status": "accept", "detail": detail}))


if __name__ == "__main__":
    main()
