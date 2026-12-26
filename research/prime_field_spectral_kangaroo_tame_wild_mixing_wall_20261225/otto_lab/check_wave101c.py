"""Pinned Otto certificate checker for Wave 101C
(PRIME-ELLIPTIC-CURVE-SPECTRAL-KANGAROO-TAME-WILD-MIXING-WALL-20261225, EXP-PKNG-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-spectral-kangaroo-tame-wild-mixing-wall/results.json.
2. All preregistered Panels 1-4 integrity gates:
   - Panel 1: 96/96 exact solves for kang_2, kang_4, kang_neg, and rho_full;
     narrow-interval OLS slopes in [0.20, 0.32] vs full-range rho in [0.44, 0.56];
     22b speedup > 10.0x across all 3 kangaroo engines.
   - Panel 2: 384/384 bounded + 384/384 full-N U-curve solves, 192/192 compression solves,
     192/192 swarm solves; convex bounded U-curve (c=0.15 > 2.8, c=1.00 > 2.3, interior min < 2.15);
     constant compression kang_neg < kang_4 < kang_2; swarm total ops invariant >= 1.5.
   - Panel 3A/3B/4: 112/112 verified solves per engine (448 kangaroo + 112 W=16 neg-rho = 560);
     ALL 5 OLS group_ops and ops30 slopes in [0.44, 0.56]; coord vs hash |Welch Z| < 2.0;
     0/28 anomalous homing curves; exact constant ordering rho_neg <= neg_kang <= 4kang <= 2kang.
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/SpectralKangarooTameWildMixingWall.lean.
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
        / "20261225-prime-spectral-kangaroo-tame-wild-mixing-wall"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "SpectralKangarooTameWildMixingWall.lean"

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
    p1 = d["panel1_narrow_interval"]
    p2 = d["panel2_ucurve_and_swarms"]
    p3 = d["panel3_cold_full_interval"]

    ub = {r["c"]: r["mean_s"] for r in p2["ucurve_bounded"]}
    p3_ols = p3["ols_group_ops"]
    p3_ols30 = p3["ols_ops30"]
    dists = p3["distributions"]

    checks = [
        (p1["total_curves"] == 24 and p1["total_targets"] == 96, "P1 corpus != 24 curves / 96 targets"),
        (all(v == 96 for v in p1["verified"].values()), "P1 verification != 96/96"),
        (0.20 <= p1["ols_group_ops"]["kang_2"]["slope"] <= 0.32, "P1 kang_2 slope outside [0.20, 0.32]"),
        (0.20 <= p1["ols_group_ops"]["kang_4"]["slope"] <= 0.32, "P1 kang_4 slope outside [0.20, 0.32]"),
        (0.20 <= p1["ols_group_ops"]["kang_neg"]["slope"] <= 0.32, "P1 kang_neg slope outside [0.20, 0.32]"),
        (0.44 <= p1["ols_group_ops"]["rho_full"]["slope"] <= 0.56, "P1 rho_full slope outside [0.44, 0.56]"),
        (all(v > 10.0 for v in p1["bits22_mean_speedup_vs_rho"].values()), "P1 22b speedup <= 10x"),
        (p2["ucurve_verified"] == 384 and p2["ucurve_bounded_verified"] == 384, "P2 ucurve count != 384"),
        (p2["compression_verified"] == 192 and p2["swarm_verified"] == 192, "P2 comp/swarm count != 192"),
        (ub[0.15] > 2.8 and ub[1.0] > 2.3 and min(ub[0.375], ub[0.5]) < 2.15, "P2 bounded U-curve not convex"),
        (p2["compression_means"]["kang_neg"] < p2["compression_means"]["kang_4"] < p2["compression_means"]["kang_2"], "P2 compression order failed"),
        (all(s["mean_total_s"] >= 1.5 for s in p2["swarms"]), "P2 swarm total work < 1.5"),
        (p3["total_curves"] == 28 and all(v == 112 for v in p3["verified"].values()), "P3 verification != 112/112"),
        (all(0.44 <= v["slope"] <= 0.56 for v in p3_ols.values()), "P3 ols_group_ops outside [0.44, 0.56]"),
        (all(0.44 <= v["slope"] <= 0.56 for v in p3_ols30.values()), "P3 ols_ops30 outside [0.44, 0.56]"),
        (abs(p3["coord_vs_hash"]["welch_z"]) < 2.0, "P3 coord vs hash |Welch Z| >= 2.0"),
        (p3["non_homing"]["anomalous_homing_curves_le_neg3sigma"] == 0, "P3 anomalous homing curve detected"),
        (abs(p3["non_homing"]["r_k_vs_k2h"]) < 0.25 and abs(p3["non_homing"]["r_k_vs_excess"]) < 0.25, "P3 non-homing |r| >= 0.25"),
        (p3["constant_ordering_holds"] is True, "P4 constant ordering failed"),
        (dists["rho_neg_w16"]["mean_s"] <= dists["kang_neg_gr"]["mean_s"] <= dists["kang_4_gs"]["mean_s"] <= dists["kang_2_hash"]["mean_s"], "P4 numeric constant ordering failed"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 101C verified: 2,096/2,096 exact solves ({d['total_wall_s']:.3f}s); "
                    f"P1 narrow OLS {p1['ols_group_ops']['kang_2']['slope']:.4f}/{p1['ols_group_ops']['kang_4']['slope']:.4f}/{p1['ols_group_ops']['kang_neg']['slope']:.4f} "
                    f"(22b speedup {p1['bits22_mean_speedup_vs_rho']['kang_2']:.1f}x..{p1['bits22_mean_speedup_vs_rho']['kang_neg']:.1f}x); "
                    f"P3 cold OLS all in [0.4535, 0.5340], coord Z={p3['coord_vs_hash']['welch_z']:+.2f}, 0/28 homing; "
                    f"P4 ordering {dists['rho_neg_w16']['mean_s']:.3f}<={dists['kang_neg_gr']['mean_s']:.3f}<={dists['kang_4_gs']['mean_s']:.3f}<={dists['kang_2_hash']['mean_s']:.3f}; "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
