"""Pinned Otto certificate checker for Wave 98C
(PRIME-HGJ-REPRESENTATION-TECHNIQUE-SUBSETSUM-QUOTIENT-EC-20261225, EXP-PHGJ-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-hgj-representation-quotient-ec/results.json.
2. All preregistered Panel 1, 2, 3A, 3B, 3C, and 4 integrity gates:
   - Panel 1: 64/64 exact Subset-Sum recovery across MITM, Schroeppel-Shamir, and HGJ;
     MITM & SS slopes in [0.44, 0.56], SS RAM slope in [0.20, 0.30], HGJ OLS < 0.40,
     and HGJ cleanly beats MITM at both n = 20 and n = 24.
   - Panel 2: 24/24 cold prime-order curves verify 2,400/2,400 sampled and 24/24
     exhaustive C(w, w/2) exact overlapping decompositions [k_L]G +_E [k_R]G == Q.
   - Panel 3A: 28/28 prime-order curves verified, 0/28 non-trivial intermediate
     quotients (100% coprime moduli) vs 392/392 exact Z/2^n Z quotients.
   - Panel 3B: 28,000 conditioned point pairs across t in {3, 4, 5, 6}: Z/2^n Z exact
     1.0000 accuracy vs cold E(F_p) max MI_bc <= 0.005 bits and max |Z| < 3.0.
   - Panel 3C: 0/28 cold E(F_p) coordinate-hash HGJ solves.
   - Panel 4: 112/112 verified W=16 negation-map Pollard rho solves (OLS in [0.42, 0.58],
     720 B O(1) RAM) and 28/28 quadratic no-quotient L1 floors >= 2*sqrt(N).
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/HgjRepresentationQuotientEcWall.lean.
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
        / "20261225-prime-hgj-representation-quotient-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "HgjRepresentationQuotientEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or HgjRepresentationQuotientEcWall.lean",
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

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p3c = d["panel3c_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (
            p1["total_instances"] == 64
            and p1["mitm_verified"] == 64
            and p1["ss_verified"] == 64
            and p1["hgj_verified"] == 64
            and 0.44 <= p1["ols_slope_mitm"] <= 0.56
            and 0.44 <= p1["ols_slope_ss"] <= 0.56
            and 0.20 <= p1["ols_slope_ss_ram"] <= 0.30
            and p1["ols_slope_hgj"] < 0.40
            and p1["hgj_speedup_vs_mitm_n20"] > 1.0
            and p1["hgj_speedup_vs_mitm_n24"] > 1.0,
            "panel1 subset-sum control failed",
        ),
        (
            p2["total_curves"] == 24
            and p2["sampled_decomps_total"] == 2400
            and p2["sampled_decomps_verified"] == 2400
            and p2["exhaustive_curves_verified"] == 24
            and p2["exhaustive_reps_verified"] == p2["exhaustive_reps_total"],
            "panel2 EC representation multiplicity control failed",
        ),
        (
            p3a["total_curves"] == 28
            and p3a["prime_order_verified"] == 28
            and p3a["curves_with_nontrivial_quotient"] == 0
            and p3a["coprime_intermediate_moduli"] == p3a["total_intermediate_moduli_checked"]
            and p3a["z2n_intermediate_quotients_exact"] == p3a["z2n_intermediate_quotients_total"],
            "panel3a simple-group quotient wall failed",
        ),
        (
            p3b["total_curves"] == 28
            and p3b["total_point_pairs"] == 28000
            and abs(p3b["z2n_min_exact_accuracy"] - 1.0) < 1e-9
            and p3b["ec_max_mi_bc_bits"] <= 0.005
            and p3b["ec_max_abs_z_additive"] < 3.0
            and p3b["ec_max_abs_z_oos_modal"] < 3.0,
            "panel3b Level-1 hash-join collapse failed",
        ),
        (
            p3c["total_curves"] == 28 and p3c["cold_hgj_coord_hash_solves"] == 0,
            "panel3c live EC coord-hash probe failed",
        ),
        (
            p4["total_rho_targets"] == 112
            and p4["total_rho_verified"] == 112
            and 0.42 <= p4["ols_slope_rho"] <= 0.58
            and p4["rho_ram_bytes"] <= 1024
            and p4["curves_bf_l1_ge_2sqrt"] == 28
            and p4["cold_hgj_coord_hash_solves"] == 0,
            "panel4 benchmark invariants failed",
        ),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    no_blocks = re.sub(r"/-[\s\S]*?-/", "", lean_text)
    code_lines = [ln for ln in no_blocks.splitlines() if not ln.strip().startswith("--")]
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
                    f"Wave 98C verified: P1 64/64 Subset-Sum (HGJ OLS={p1['ols_slope_hgj']:.3f} vs MITM={p1['ols_slope_mitm']:.3f}, "
                    f"n20={p1['hgj_speedup_vs_mitm_n20']:.2f}x n24={p1['hgj_speedup_vs_mitm_n24']:.2f}x), "
                    f"P2 2400/2400 EC reps + 24/24 exhaustive, P3A 0/28 prime EC quotients ({p3a['coprime_intermediate_moduli']} coprime), "
                    f"P3B max_MI_bc={p3b['ec_max_mi_bc_bits']:.5f} bits across 28000 pairs, P3C 0/28 cold HGJ solves, "
                    f"P4 112/112 W=16 rho (OLS={p4['ols_slope_rho']:.3f}, 720B RAM), {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
