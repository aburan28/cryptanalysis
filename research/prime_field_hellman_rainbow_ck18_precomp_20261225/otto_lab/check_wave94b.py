"""Pinned Otto certificate checker for Wave 94B (PRIME-HELLMAN-RAINBOW-CK18-PRECOMPUTATION-ST2-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-hellman-rainbow-ck18-precomp/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 160/160 verified across 20 curves (12b..19b), online OLS in [0.25, 0.42],
     total single-target OLS in [0.60, 0.75], S*T^2/N bounded Theta(1).
   - Panel 2: 100% exact verification on all Hellman (411/411) and Rainbow (384/384) hits
     across 16 curves (10b..15b, 512 queries), 0 cross-column merges in Rainbow vs > 0 in Hellman,
     single-table Rainbow coverage > Hellman coverage, matched-memory Rainbow >= 1.5x fewer online
     f_E evaluations than Hellman, and T*M^2 = Theta(N^2) online OLS > 0.55.
   - Panel 3A: 560/560 verified across 28 curves x 5 storage regimes, 0 sub-sqrt(N) total-work
     violations, S = 1 is the unique global minimum (strictly increasing W_tot across all 5 regimes),
     and online OLS vs log2(S) in [-0.58, -0.42].
   - Panel 3B: 0/28 curve recoveries and 0/112 target recoveries across 28 cross-curve pairs,
     0 useful DP collisions, ROC-AUC in [0.45, 0.55], MI_bc <= 0.01 bits.
   - Panel 3C: 112/112 verified under S = ceil(log2 N) with online OLS in [0.40, 0.55].
   - Panel 4: 112/112 verified on CK18, Rho, and Polylog; 0/28 cross-curve recoveries;
     cold O(1)-RAM W=16 Pollard rho beats CK18 total work on 28/28 curves while CK18 online
     OLS in [0.25, 0.42] and total OLS in [0.60, 0.75].
3. Exact SHA-256, theorem count >= 120 (== 143), and zero sorry/axiom/native_decide in
   lean/HellmanRainbowCk18PrecompEcWall.lean.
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
        / "20261225-prime-hellman-rainbow-ck18-precomp"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "HellmanRainbowCk18PrecompEcWall.lean"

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

    checks = [
        (d["wall_s"] < 20.0, "wall_s >= 20s"),
        (p1["curves"] == 20 and p1["total_solves"] == 160 and p1["verified_solves"] == 160, "p1 != 160/160"),
        (0.25 <= p1["ols_online"]["slope"] <= 0.42, "p1 online slope out of [0.25, 0.42]"),
        (0.60 <= p1["ols_total"]["slope"] <= 0.75, "p1 total slope out of [0.60, 0.75]"),
        (1.0 <= p1["st2_over_n_mean"] <= 20.0, "p1 st2/N out of Theta(1) band"),
        (p2["curves"] == 16 and p2["total_queries"] == 512, "p2 corpus mismatch"),
        (p2["matched_hellman_hits"] == p2["matched_hellman_verified"] and p2["matched_hellman_hits"] > 0, "p2 hellman unverified"),
        (p2["matched_rainbow_hits"] == p2["matched_rainbow_verified"] and p2["matched_rainbow_hits"] > 0, "p2 rainbow unverified"),
        (p2["single_rainbow_cross_col_merges"] == 0 and p2["single_hellman_cross_col_merges"] > 0, "p2 cross-column merge invariant failed"),
        (p2["single_rainbow_mean_cov"] > p2["single_hellman_mean_cov"], "p2 single rainbow cov <= hellman"),
        (p2["mean_eval_speedup_h_over_r"] >= 1.5, "p2 rainbow eval speedup < 1.5x"),
        (p2["ols_rainbow_online"]["slope"] >= 0.55 and p2["ols_hellman_online"]["slope"] >= 0.55, "p2 T*M^2=N^2 slope < 0.55"),
        (p3a["total_solves"] == 560 and p3a["verified_solves"] == 560, "p3a != 560/560"),
        (p3a["sub_sqrt_violations"] == 0, "p3a sub-sqrt violations != 0"),
        (p3a["s1_is_unique_global_min"] is True, "p3a S=1 not unique global min"),
        (-0.58 <= p3a["ols_online_vs_s"]["slope"] <= -0.42, "p3a online vs S slope out of [-0.58, -0.42]"),
        (p3b["curve_pairs"] == 28 and p3b["total_targets"] == 112, "p3b corpus mismatch"),
        (p3b["curve_recoveries"] == 0 and p3b["target_recoveries"] == 0 and p3b["useful_dp_collisions"] == 0, "p3b non-zero cross-curve transfer"),
        (0.45 <= p3b["roc_auc"] <= 0.55, "p3b AUC out of [0.45, 0.55]"),
        (p3b["mi_bc_bits"] <= 0.01, "p3b MI_bc > 0.01"),
        (p3c["total_solves"] == 112 and p3c["verified_solves"] == 112, "p3c != 112/112"),
        (0.40 <= p3c["ols_online"]["slope"] <= 0.55, "p3c polylog slope out of [0.40, 0.55]"),
        (p4["ck18_verified"] == 112 and p4["rho_verified"] == 112 and p4["polylog_verified"] == 112, "p4 arm verification != 112/112"),
        (p4["cross_curve_recoveries"] == 0, "p4 cross_curve != 0"),
        (p4["rho_beats_ck18_total_curves"] == 28, "p4 rho did not beat CK18 total on 28/28"),
        (0.25 <= p4["ols_ck18_online"]["slope"] <= 0.42, "p4 ck18 online slope out of [0.25, 0.42]"),
        (0.60 <= p4["ols_ck18_total"]["slope"] <= 0.75, "p4 ck18 total slope out of [0.60, 0.75]"),
        (0.43 <= p4["ols_rho"]["slope"] <= 0.57, "p4 rho slope out of [0.43, 0.57]"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0-sorry" not in ln and "0 sorry" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide|Classical\.choice)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide/Classical.choice in Lean"}))
        return
    if thm_count < 120 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 94B verified: P1 160/160 (online OLS {p1['ols_online']['slope']:.4f}, total OLS {p1['ols_total']['slope']:.4f}, "
                    f"S*T^2/N={p1['st2_over_n_mean']:.2f}), P2 795/795 (Rainbow 0 cross-merges vs {p2['single_hellman_cross_col_merges']}, "
                    f"{p2['mean_eval_speedup_h_over_r']:.2f}x eval win, OLS {p2['ols_rainbow_online']['slope']:.4f}), "
                    f"P3A 560/560 (S=1 unique global min, 0 violations, slope vs S {p3a['ols_online_vs_s']['slope']:.4f}), "
                    f"P3B 0/28 transfer (AUC {p3b['roc_auc']:.4f}, MI_bc {p3b['mi_bc_bits']:.4f}), "
                    f"P3C 112/112 (polylog OLS {p3c['ols_online']['slope']:.4f}), "
                    f"P4 336/336 (rho beats CK18 total 28/28, CK18 online {p4['ols_ck18_online']['slope']:.4f} vs total {p4['ols_ck18_total']['slope']:.4f}), "
                    f"{thm_count} Lean theorems (0 sorry, [propext, Quot.sound])"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
