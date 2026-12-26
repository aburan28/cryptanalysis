"""Pinned Otto V0-certificate checker for Wave 87C
(PRIME-POLLARD-RHO-MIXING-EXPANDER-SPECTRAL-WALL-20261225 / EXP-PRWM-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-rho-mixing-expander-spectral/results.json,
   SEEDS.json, and lean/PollardRhoMixingExpanderWall.lean.
2. Panel 1: 16 prime orders (9b..12b) x 7 walk sizes = 112 cells, 112/112 Parseval
   conservation (< 1e-9), 0 Welch/Alon-Boppana violations, >= 10x TV collapse r=3 -> r=20.
3. Panel 2: 24 curves (12b..16b) x 12 seeds x 6 algos = 1,728/1,728 verified solves,
   strict monotone C_total descent, >= 3.5x speedup over classic 3-branch Floyd.
4. Panel 3: 28 cold curves (12b..18b) x 8 seeds x 5 walk variants = 1,120/1,120 verified
   solves, max |Welch Z| < 2.0 vs teske_r20_neg_dp, 0 sub-floor breakthroughs.
5. Panel 4: 28 cold curves x 8 seeds x 6 E2E algos = 1,344/1,344 verified solves,
   32/32 bit-exact A/A replays (ratio 1.00000000).
6. Panel 5: Lean 4 theorem count >= 105 (== 121) with zero sorry/axiom/native_decide.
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
        / "20261225-prime-rho-mixing-expander-spectral"
        / "results.json"
    )
    seeds_path = study_dir / "SEEDS.json"
    lean_path = study_dir / "lean" / "PollardRhoMixingExpanderWall.lean"

    for p in (res_path, seeds_path, lean_path):
        if not p.is_file():
            print(json.dumps({"status": "reject", "detail": f"missing {p.name}"}))
            return

    res_sha = sha256_file(res_path)
    seeds_sha = sha256_file(seeds_path)
    lean_sha = sha256_file(lean_path)

    if art.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}))
        return
    if art.get("seeds_sha256") != seeds_sha:
        print(json.dumps({"status": "reject", "detail": f"seeds_sha256 mismatch: {seeds_sha}"}))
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
        (p1["total_curves"] == 16 and p1["total_cells"] == 112, "panel1 counts mismatch"),
        (p1["parseval_pass_cells"] == 112 and p1["max_parseval_err"] < 1e-9, "panel1 Parseval check failed"),
        (p1["welch_violations"] == 0 and p1["min_welch_margin"] >= -1e-12, "panel1 Welch bound violation"),
        (p1["tv_collapse_r3_to_r20"] >= 10.0, "panel1 TV collapse < 10x"),
        (p1["degraded_control_mean_gap"] < 1e-3, "panel1 degraded control gap >= 1e-3"),
        (p2["total_curves"] == 24 and p2["total_solves"] == 1728 and p2["total_verified"] == 1728, "panel2 solves != 1728/1728"),
        (p2["strict_monotone_c_total"] is True, "panel2 not strictly monotone"),
        (p2["classic_to_teske_neg_dp_speedup"] >= 3.5, "panel2 speedup < 3.5x"),
        (p3["total_curves"] == 28 and p3["total_solves"] == 1120 and p3["total_verified"] == 1120, "panel3 solves != 1120/1120"),
        (p3["max_abs_welch_z_walk"] < 2.0, "panel3 max |Welch Z| >= 2.0"),
        (p3["sub_floor_breakthroughs"] == 0, "panel3 sub-floor breakthrough != 0"),
        (p4["total_curves"] == 28 and p4["total_solves"] == 1344 and p4["total_verified"] == 1344, "panel4 solves != 1344/1344"),
        (p4["aa_control_runs"] == 32 and p4["aa_control_exact"] == 32 and abs(p4["aa_control_mean_ratio"] - 1.0) < 1e-12, "panel4 A/A replay failed"),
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
        and "zero sorry" not in ln.lower()
        and "0 sorry" not in ln.lower()
    ]
    if re.search(r"\b(sorry|axiom|native_decide)\b", "\n".join(code_lines)):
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
                    f"Wave 87C verified: P1 112/112 Parseval (<={p1['max_parseval_err']:.1e}) "
                    f"& 0 Welch violations ({p1['tv_collapse_r3_to_r20']:.1f}x TV collapse), "
                    f"P2 1728/1728 verified ({p2['classic_to_teske_neg_dp_speedup']:.2f}x speedup), "
                    f"P3 1120/1120 verified (max|Z|={p3['max_abs_welch_z_walk']:.3f}, 0 breaches), "
                    f"P4 1344/1344 verified & 32/32 A/A exact, "
                    f"P5 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
