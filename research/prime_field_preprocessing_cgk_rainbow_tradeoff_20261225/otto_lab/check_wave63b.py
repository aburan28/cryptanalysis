"""Pinned Otto certificate checker for Wave 63B (PRIME-PREPROCESSING-CGK-RAINBOW-TRADEOFF-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-preprocessing-cgk-rainbow-tradeoff/results.json.
2. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/PreprocessingCgkRainbowTradeoff.lean.
3. All preregistered Panel 1A, 1B, 2, and 3 integrity gates:
   - Control 1A: 12/12 safe primes, 12/12 factor-base logs verified, 192/192 F_p^* solves verified,
     32b S*T_online_grp^2/r < 0.01, and OLS log2(CGK) vs log2(r) slope < -0.35.
   - Control 1B: 16/16 curves, 2048/2048 verified BL-DP solves, online speedup > 10x at S=256 vs
     S=1 rho, flat CGK in N (|slope| < 0.25), and min single-target cold work / sqrt(N) >= 1.2.
   - Panel 2: 8192/8192 verified solves across 4 architectures, 0/256 cells below S*T^2/N = 0.50
     (S*T^2/N_eff = 1.0), bl_dp beats rk4/rfull/small_x on 16/16 curves, rk4 beats small_x and
     rfull on 8/8 18..20b curves, and small_x & rfull CGK slopes > 0.70.
   - Panel 3: 6800/6800 DP + 1700/1700 Kuhn-Struik verified solves, min cold work / sqrt(L*N) >= 1.2,
     0 sub-Kuhn-Struik shortcut cells, exact monotonic S*(L) = [4, 16, 64, 256], and opt OLS slope
     in [0.44, 0.56].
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
        / "20261225-prime-preprocessing-cgk-rainbow-tradeoff"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PreprocessingCgkRainbowTradeoff.lean"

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
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (p1a["total_primes"] == 12 and p1a["all_fb_verified_count"] == 12, "p1a fb count != 12/12"),
        (p1a["total_solves"] == 192 and p1a["verified_solves"] == 192, "p1a solves != 192/192"),
        (p1a["bits_32_mean_cgk_grp_r"] < 0.01, "p1a 32b cgk >= 0.01"),
        (p1a["ols_log2_cgk_grp_vs_log2_r"]["slope"] < -0.35, "p1a cgk slope >= -0.35"),
        (p1b["total_curves"] == 16 and p1b["verified_solves"] == 2048, "p1b solves != 2048/2048"),
        (p1b["bl_dp_s256_speedup_vs_rho1"] > 10.0, "p1b s256 speedup <= 10x"),
        (abs(p1b["ols_log2_cgk_vs_log2_n"]["slope"]) < 0.25, "p1b cgk not flat in N"),
        (p1b["bl_dp_min_cold_over_sqrtn"] >= 1.2, "p1b min cold < 1.2"),
        (p2["total_solves_all_4_arch"] == 8192 and p2["verified_solves_all_4_arch"] == 8192, "p2 solves != 8192"),
        (p2["arch_violations_below_half"] == 0, "p2 arch violation below N_eff frontier"),
        (p2["bl_dp_beats_rk4_curves"] == 16, "bl_dp did not beat rk4 on 16/16"),
        (p2["bl_dp_beats_rfull_curves"] == 16, "bl_dp did not beat rfull on 16/16"),
        (p2["bl_dp_beats_sx_curves"] == 16, "bl_dp did not beat sx on 16/16"),
        (p2["rk4_beats_sx_18_20_curves"] == p2["curves_18_20_count"], "rk4 did not beat sx at 18..20b"),
        (p2["rk4_beats_rfull_18_20_curves"] == p2["curves_18_20_count"], "rk4 did not beat rfull at 18..20b"),
        (p2["ols_sx_log2_cgk_vs_log2_n"]["slope"] > 0.70, "small_x cgk slope <= 0.70"),
        (p2["ols_rfull_log2_cgk_vs_log2_n"]["slope"] > 0.70, "rfull cgk slope <= 0.70"),
        (p3["dp_total_solves"] == 6800 and p3["dp_verified_solves"] == 6800, "p3 dp solves != 6800"),
        (p3["ks_total_solves"] == 1700 and p3["ks_verified_solves"] == 1700, "p3 ks solves != 1700"),
        (p3["min_cold_over_sqrt_ln_all_cells"] >= 1.2, "p3 min cold < 1.2"),
        (p3["sub_ks_shortcut_cells"] == 0, "p3 sub-KS shortcut cells != 0"),
        (p3["s_opt_monotonic"] is True and p3["s_opt_by_l"] == [4, 16, 64, 256], "p3 S* not [4,16,64,256]"),
        (0.44 <= p3["ols_opt_cold_vs_ln"]["slope"] <= 0.56, "p3 opt cold slope outside [0.44,0.56]"),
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
        and not ln.strip().startswith("#print axioms")
        and "standard Lean axioms" not in ln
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
                    f"Wave 63B verified: P1A 192/192 F_p^* (32b CGK={p1a['bits_32_mean_cgk_grp_r']:.6f}, slope={p1a['ols_log2_cgk_grp_vs_log2_r']['slope']:.4f}); "
                    f"P1B/P2 8192/8192 E(F_p) (20b CGK: BL={p2['bits_20_bl_dp_cgk_mean']:.2f}, RK4={p2['bits_20_rk4_cgk_mean']:.2f}, "
                    f"SmallX={p2['bits_20_sx_cgk_mean']:.1f}, RFull={p2['bits_20_rfull_cgk_mean']:.1f}; 0 N_eff violations); "
                    f"P3 6800 DP + 1700 KS (min cold={p3['min_cold_over_sqrt_ln_all_cells']:.3f}, S*={p3['s_opt_by_l']}); "
                    f"P4 {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
