"""Pinned Otto certificate checker for Wave 106D
(PRIME-BRANCHING-PROGRAM-TIME-SPACE-TRADEOFF-BEAME-BSGS-RHO-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-time-space-tradeoff-beame-bsgs-rho-ec/results.json.
2. All preregistered Panel 1A, 1B, 2, 3A, 3B, and 4 integrity gates:
   - Panel 1A: 120/120 verified cells (1,920/1,920 solves), 0 bound violations,
     mean T*S/N in [0.46, 0.54], 24/24 unique AM-GM global minima at S = ceil(sqrt(N)).
   - Panel 1B: 512/512 verified solves per S (1,024/1,024 total), genuine online speedup
     (N^(1/3) < N^(1/4)), 16/16 single-target P + T >= sqrt(N), min CGK >= 1.0.
   - Panel 2: 24/24 smooth-order solves (q_max <= 37), peak baby table <= 7 entries,
     OLS total-ops slope < 0.25.
   - Panel 3A & Panel 4: 6x112/112 verified solves, 0/28 sub-rho curves, all 6 slopes >= 0.45,
     rho RAM == 720 B, rho beats N^(1/4), N^(2/3), single-target DP on 28/28 curves
     and N^(1/3) on >= 26/28 curves.
   - Panel 3B: 28,000 held-out targets across 28 cold curves, 0/28 leaking curves,
     0/28 CGK violations, max |Z| < 3.5, mean MI_bc <= 0.005 bits.
3. Exact SHA-256, theorem count >= 165, and zero sorry/axiom/native_decide in
   lean/BranchingProgramTimeSpaceTradeoffEcWall.lean.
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
        / "20261225-prime-time-space-tradeoff-beame-bsgs-rho-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "BranchingProgramTimeSpaceTradeoffEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or BranchingProgramTimeSpaceTradeoffEcWall.lean",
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
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]

    checks = [
        (
            p1a["cells_total"] == 120
            and p1a["cells_verified"] == 120
            and p1a["solves_total"] == 1920
            and p1a["solves_verified"] == 1920
            and p1a["bound_violations"] == 0,
            "p1a verification/bound failed",
        ),
        (
            0.46 <= p1a["mean_ts_over_n"] <= 0.54
            and p1a["unique_global_min_at_sqrt_curves"] == 24,
            "p1a AM-GM U-curve check failed",
        ),
        (
            p1b["total_solves_per_s"] == 512
            and p1b["n14_verified"] == 512
            and p1b["n13_verified"] == 512,
            "p1b verification != 512/512",
        ),
        (
            p1b["online_speedup_n13_over_n14"] > 1.1
            and p1b["curves_n14_single_ge_sqrt"] == 16
            and p1b["curves_n13_single_ge_sqrt"] == 16
            and p1b["min_cgk_n14"] >= 1.0
            and p1b["min_cgk_n13"] >= 1.0,
            "p1b multi-target speedup / CGK check failed",
        ),
        (
            p2["num_curves"] == 24
            and p2["verified_solves"] == 24
            and p2["max_q_factor"] <= 37
            and p2["max_table_entries"] <= 7
            and p2["ols_total_ops"]["slope"] < 0.25,
            "p2 smooth positive control failed",
        ),
        (
            p3a["total_solves_per_regime"] == 112
            and p3a["verified_rho"] == 112
            and p3a["verified_bsgs_n14"] == 112
            and p3a["verified_bsgs_n13"] == 112
            and p3a["verified_bsgs_n12"] == 112
            and p3a["verified_bsgs_n23"] == 112
            and p3a["verified_dp_n13_k1"] == 112
            and p3a["sub_rho_curves"] == 0
            and p3a["rho_ram_bytes"] == 720,
            "p3a verification/RAM/sub-rho check failed",
        ),
        (
            p3a["ols_rho"]["slope"] >= 0.45
            and p3a["ols_bsgs_n12"]["slope"] >= 0.45
            and p3a["ols_bsgs_n13"]["slope"] >= 0.60
            and p3a["ols_bsgs_n14"]["slope"] >= 0.70
            and p3a["ols_bsgs_n23"]["slope"] >= 0.60
            and p3a["ols_dp_n13_k1"]["slope"] >= 0.60,
            "p3a OLS slope check failed",
        ),
        (
            p3a["rho_beats_bsgs_n14_curves"] == 28
            and p3a["rho_beats_bsgs_n23_curves"] == 28
            and p3a["rho_beats_dp_n13_k1_curves"] == 28
            and p3a["rho_beats_bsgs_n13_curves"] >= 26,
            "p3a rho head-to-head dominance check failed",
        ),
        (
            p3b["total_heldout_targets"] == 28000
            and p3b["leaking_curves"] == 0
            and p3b["cgk_violation_curves"] == 0
            and p3b["max_abs_z"] < 3.5
            and p3b["mean_hash_mi_bc_bits"] <= 0.005
            and p3b["mean_prefix_mi_bc_bits"] <= 0.005,
            "p3b compact bit-advice null check failed",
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
        and "Zero sorry" not in ln
        and "standard constructive axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "forbidden sorry/axiom/native_decide in Lean",
                }
            )
        )
        return
    if thm_count < 165 or art.get("lean_theorem_count") != thm_count:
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
                    f"Wave 106D verified: P1A 120/120 cells & 1,920/1,920 solves (24/24 unique min @sqrt(N), T*S/N={p1a['mean_ts_over_n']:.4f}), "
                    f"P1B 1,024/1,024 DP ({p1b['online_speedup_n13_over_n14']:.3f}x online, CGK>={p1b['min_cgk_n13']:.2f}), "
                    f"P2 24/24 smooth (q_max={p2['max_q_factor']}, S<={p2['max_table_entries']}, OLS={p2['ols_total_ops']['slope']:.4f}), "
                    f"P3A/4 672/672 cold (0/28 sub-rho, rho {p3a['ols_rho']['slope']:.4f} @720B, b12 {p3a['ols_bsgs_n12']['slope']:.4f}, dp13 {p3a['ols_dp_n13_k1']['slope']:.4f}), "
                    f"P3B 28,000 targets (0/28 leaks, max|Z|={p3b['max_abs_z']:.2f}), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
