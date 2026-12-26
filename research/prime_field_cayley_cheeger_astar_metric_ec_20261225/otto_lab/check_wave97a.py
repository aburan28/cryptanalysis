"""Pinned Otto certificate checker for Wave 97A
(PRIME-CAYLEY-GRAPH-CHEEGER-MINCUT-ASTAR-METRIC-EC-WALL-20261225, EXP-PCAY-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-cayley-cheeger-astar-metric-ec/results.json.
2. All preregistered Panel 1, 2, 3A, 3B, 3C, and 4 integrity gates:
   - Panel 1: 16/16 2D tori, 64/64 exact A* & BFS shortest paths, A* OLS in [0.42, 0.58],
     BFS OLS in [0.90, 1.10], speedup at 65,536 > 100x, 16/16 exact Phi=1/m (OLS in [-0.52, -0.48]),
     0 Cheeger violations, torus control r == 1.0 & AUC == 1.0.
   - Panel 2: 16/16 curves 8b..14b with diam <= ceil(log2 N)/2 + 1 (max <= 8 at 14b),
     64/64 verified [k_rec]G == Q across unidir BFS (OLS in [0.90, 1.15]),
     split-basis bidir MITM (OLS in [0.42, 0.58]), and shared-ball bidir BFS (64/64 verified).
   - Panel 3A: 16/16 curves 8b..11b with eigvec residual < 1e-10, 0 Cheeger violations,
     16/16 S_pow2 high conductance (Phi_lb >= 0.14, Phi_sweep >= 0.17, h_sweep >= 3.8),
     and S_rand min Phi_sweep >= 0.19.
   - Panel 3B: 28/28 cold curves 12b..18b (28,000/28,000 dist_Cay <= wt_NAF),
     max pooled |r| <= 0.02, all 4 AUCs in [0.490, 0.510], all 4 MI_bc <= 0.001 bits.
   - Panel 3C & 4: 0/28 cold A* coord sub-rho solves, 0/28 cold ALT-16 sub-rho solves,
     112/112 verified W=16 negation-map Pollard rho solves, OLS in [0.42, 0.58], O(1) RAM <= 1024 B.
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/CayleyGraphCheegerAstarMetricEcWall.lean.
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
        / "20261225-prime-cayley-cheeger-astar-metric-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "CayleyGraphCheegerAstarMetricEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or CayleyGraphCheegerAstarMetricEcWall.lean",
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
            p1["total_tori"] == 16
            and p1["total_queries"] == 64
            and p1["astar_exact_shortest"] == 64
            and p1["bfs_exact_shortest"] == 64
            and 0.42 <= p1["ols_slope_astar_expansions"] <= 0.58
            and 0.90 <= p1["ols_slope_bfs_expansions"] <= 1.10
            and p1["speedup_at_65536"] > 100.0
            and p1["cheeger_exact_1_over_m_tori"] == 16
            and p1["cheeger_ineq_violations"] == 0
            and -0.52 <= p1["ols_slope_torus_phi_sweep"] <= -0.48
            and abs(p1["torus_metric_pearson_r"] - 1.0) < 1e-9
            and abs(p1["torus_metric_auc"] - 1.0) < 1e-9,
            "panel1 torus A* & Cheeger positive control failed",
        ),
        (
            p2["total_curves"] == 16
            and p2["total_targets"] == 64
            and p2["diam_bound_ok_curves"] == 16
            and p2["max_diam_14b"] <= 8
            and p2["unidir_bfs_verified"] == 64
            and p2["bidir_bfs_verified"] == 64
            and p2["shared_bidir_bfs_verified"] == 64
            and 0.90 <= p2["ols_slope_unidir_nodes"] <= 1.15
            and 0.42 <= p2["ols_slope_bidir_nodes"] <= 0.58,
            "panel2 Cayley diameter & bidir-BFS control failed",
        ),
        (
            p3a["total_curves"] == 16
            and p3a["max_eigvec_residual"] < 1e-10
            and p3a["cheeger_ineq_violations"] == 0
            and p3a["curves_pow2_high_conductance"] == 16
            and p3a["pow2_min_phi_lb"] >= 0.14
            and p3a["pow2_min_phi_sweep"] >= 0.17
            and p3a["pow2_min_h_sweep"] >= 3.8
            and p3a["rand_min_phi_sweep"] >= 0.19,
            "panel3a Cayley Cheeger conductance invariants failed",
        ),
        (
            p3b["total_curves"] == 28
            and p3b["total_pairs"] == 28000
            and p3b["naf_upper_bound_ok"] == 28000
            and p3b["max_pooled_abs_r"] <= 0.02
            and 0.490 <= p3b["min_pooled_auc"]
            and p3b["max_pooled_auc"] <= 0.510
            and p3b["max_pooled_mi_bc_bits"] <= 0.001,
            "panel3b metric distortion invariants failed",
        ),
        (
            p3c["total_curves"] == 28
            and p3c["total_targets"] == 112
            and p3c["astar_coord_subrho_curves"] == 0
            and p3c["alt16_subrho_curves"] == 0,
            "panel3c cold A*/ALT sub-rho failure invariants failed",
        ),
        (
            p4["rho_total_targets"] == 112
            and p4["rho_verified"] == 112
            and 0.42 <= p4["rho_ols_slope_ops"] <= 0.58
            and p4["rho_ram_bytes"] <= 1024
            and p4["cold_astar_coord_subrho_curves"] == 0
            and p4["cold_alt16_subrho_curves"] == 0,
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
                    f"Wave 97A verified: P1 64/64 torus A* (OLS={p1['ols_slope_astar_expansions']:.3f} vs BFS={p1['ols_slope_bfs_expansions']:.3f}, "
                    f"{p1['speedup_at_65536']:.1f}x at 65536, 16/16 Phi=1/m OLS={p1['ols_slope_torus_phi_sweep']:.3f}), "
                    f"P2 64/64 Cayley MITM (diam14<={p2['max_diam_14b']}, split OLS={p2['ols_slope_bidir_nodes']:.3f}, shared={p2['ols_slope_shared_bidir_nodes']:.3f}, unidir={p2['ols_slope_unidir_nodes']:.3f}), "
                    f"P3A 16/16 high-Phi (pow2>={p3a['pow2_min_phi_sweep']:.3f}, rand>={p3a['rand_min_phi_sweep']:.3f}), "
                    f"P3B 28k pairs max|r|={p3b['max_pooled_abs_r']:.4f} AUC=[{p3b['min_pooled_auc']:.4f},{p3b['max_pooled_auc']:.4f}] MI<={p3b['max_pooled_mi_bc_bits']:.5f}b, "
                    f"P3C/P4 A*=0/28 ALT=0/28 vs 112/112 W=16 rho (OLS={p4['rho_ols_slope_ops']:.3f}, {p4['rho_ram_bytes']} B RAM), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
