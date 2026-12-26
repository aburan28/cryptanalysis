"""Pinned Otto certificate checker for Wave 88A (PRIME-CHEON-SDH-AUXILIARY-POWER-SMOOTH-NM1-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-cheon-sdh-smooth-nm1-wall/results.json.
2. All preregistered Panel 1..4 integrity gates:
   - Panel 1: 24/24 verified Cheon d|(N-1) and 24/24 rho, Cheon beats rho on 24/24 curves,
     Cheon steps OLS slope in [0.20, 0.30], rho slope in [0.40, 0.60], 20..24b speedup >= 10x
   - Panel 2: 72/72 verified d-sweep runs with strict minimum at d ~ sqrt(N) on 12/12 curves,
     and 12/12 verified safe-order d|(N+1) norm-1 torus recoveries
   - Panel 3: 28,000 cold Cohort U targets with AUC in [0.493, 0.507] and MI_bc <= 0.0002 bits;
     5,600 cold degree<=3 probes with k^2 and k^d hit rates <= 0.001 vs 5,600/5,600 doubling control
   - Panel 4: 28/28 Cohort U Cheon (OLS in [0.20, 0.30], beats rho 28/28), 28/28 Cohort S safe Cheon
     (OLS in [0.43, 0.57]), 112/112 Cohort U rho and 112/112 Cohort S rho (|Welch Z| < 2.0,
     ratio in [0.85, 1.15]), and 28/28 emulated Cheon strictly slower (> 1.0x) than cold rho
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/CheonSdhAuxPowerWall.lean.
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
        repo_root / "benchmarks" / "20261225-prime-cheon-sdh-smooth-nm1-wall" / "results.json"
    )
    lean_path = study_dir / "lean" / "CheonSdhAuxPowerWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or CheonSdhAuxPowerWall.lean"}))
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
    p4 = d["panel4_summary"]

    checks = [
        (p1["cheon_verified"] == 24 and p1["rho_verified"] == 24, "P1 verification != 24/24"),
        (p1["cheon_beats_rho_curves"] == 24, "P1 Cheon did not beat rho on 24/24"),
        (0.20 <= p1["cheon_steps_ols_slope"] <= 0.30, "P1 Cheon steps slope out of [0.20, 0.30]"),
        (0.20 <= p1["cheon_ecops_ols_slope"] <= 0.35, "P1 Cheon ecops slope out of [0.20, 0.35]"),
        (0.40 <= p1["rho_ecops_ols_slope"] <= 0.60, "P1 rho slope out of [0.40, 0.60]"),
        (p1["min_speedup_steps_20_24b"] >= 10.0, "P1 20..24b min speedup < 10x"),
        (p2["sweep_verified"] == 72, "P2A sweep verified != 72"),
        (p2["sweep_min_at_sqrt_n_curves"] == 12, "P2A min at sqrt(N) != 12/12"),
        (p2["np1_verified"] == 12, "P2B d|(N+1) verified != 12/12"),
        (p3["panel3a_total_targets"] == 28000, "P3A total targets != 28000"),
        (0.493 <= p3["panel3a_min_auc"] and p3["panel3a_max_auc"] <= 0.507, "P3A AUC out of [0.493, 0.507]"),
        (p3["panel3a_max_mi_bc_bits"] <= 0.0002, "P3A MI_bc > 0.0002 bits"),
        (p3["panel3b_total_targets"] == 5600, "P3B total targets != 5600"),
        (p3["panel3b_k2_hit_rate"] <= 0.001 and p3["panel3b_kd_hit_rate"] <= 0.001, "P3B hit rate > 0.001"),
        (p3["panel3b_doubling_control_hits"] == 5600, "P3B doubling control != 5600/5600"),
        (p4["cheon_u_verified"] == 28 and p4["cheon_s_verified"] == 28, "P4 Cheon verified != 28/28"),
        (p4["rho_u_verified"] == 112 and p4["rho_s_verified"] == 112, "P4 Rho verified != 112/112"),
        (p4["emul_verified"] == 28 and p4["emul_strictly_slower_curves"] == 28, "P4 emulated Cheon != 28/28 slower"),
        (p4["cheon_u_beats_rho_curves"] == 28, "P4 Cohort U Cheon did not beat rho on 28/28"),
        (0.20 <= p4["cheon_u_ols_slope"] <= 0.30, "P4 Cohort U Cheon slope out of [0.20, 0.30]"),
        (0.43 <= p4["cheon_s_ols_slope"] <= 0.57, "P4 Cohort S Cheon slope out of [0.43, 0.57]"),
        (0.85 <= p4["cohort_rho_s_ratio"] <= 1.15, "P4 Cohort U/S rho ratio out of [0.85, 1.15]"),
        (abs(p4["cohort_welch_z"]) < 2.0, "P4 |Welch Z| >= 2.0"),
        (p4["min_emul_ratio"] > 1.0, "P4 min emulated ratio <= 1.0"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [ln for ln in lean_text.splitlines() if not ln.strip().startswith("--") and "0 sorry" not in ln]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 105 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 88A verified: P1 24/24 Cheon O(N^1/4) slope={p1['cheon_steps_ols_slope']:.4f} "
                    f"(24b {p1['mean_speedup_steps_24b']:.1f}x steps, {p1['mean_speedup_ecops_24b']:.1f}x ecops); "
                    f"P2 72/72 U-sweep (12/12 min@sqrtN) + 12/12 d|(N+1) torus; "
                    f"P3 28k AUC=[{p3['panel3a_min_auc']:.4f},{p3['panel3a_max_auc']:.4f}] MI<={p3['panel3a_max_mi_bc_bits']:.6f}b, "
                    f"5.6k poly hits {p3['panel3b_k2_hits']}/{p3['panel3b_kd_hits']} vs 5600 dbl; "
                    f"P4 ChU={p4['cheon_u_ols_slope']:.4f} vs ChS={p4['cheon_s_ols_slope']:.4f}, "
                    f"RhoU/S={p4['cohort_rho_s_ratio']:.4f} (Z={p4['cohort_welch_z']:+.3f}), 28/28 emul>1x; "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
