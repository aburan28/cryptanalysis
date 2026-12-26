"""Pinned Otto certificate checker for Wave 88B (PRIME-ONE-MORE-DLOG-OMDL-RANK-RIGIDITY-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-one-more-dlog-omdl-wall/results.json.
2. All preregistered Panels 1-4 integrity gates:
   - Panel 1: 24/24 composite CRT 1-query solves (96/96 residues), 84/84 dependent prime solves (476/476 keys)
   - Panel 2: 140/140 exact rank q, 140/140 exact 1D nullspace, 140/140 verified full (q+1)-key recoveries
   - Panel 3A: 28,000 cold trials, all 4 predictors AUC in [0.493, 0.507], max MI_bc <= 0.0002 bits,
     affine positive control AUC >= 0.99
   - Panel 3B: 112/112 cold q=0 rho & 112/112 q=64 seeded rho verified, ratio in [0.88, 1.12], |Welch Z| < 2.0
   - Panel 4: 112/112 OMDL-q16 after elim+rho verified (1,904/1,904 keys), ratio in [0.88, 1.12],
     |Welch Z| < 2.0, OLS slopes in [0.44, 0.56], known_key_interp_probe 0/28 recovered
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/OneMoreDlogRankRigidityWall.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-one-more-dlog-omdl-wall" / "results.json"
    lean_path = study_dir / "lean" / "OneMoreDlogRankRigidityWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or OneMoreDlogRankRigidityWall.lean"}))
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
        (p1["composite_total"] == 24 and p1["composite_verified"] == 24, "panel1 composite CRT != 24/24"),
        (p1["composite_residues_recovered"] == 96 and p1["composite_residues_total"] == 96, "panel1 residues != 96/96"),
        (p1["dep_total"] == 84 and p1["dep_verified"] == 84, "panel1 dep != 84/84"),
        (p1["dep_keys_verified"] == 476 and p1["dep_keys_total"] == 476, "panel1 dep keys != 476/476"),
        (p2["total_instances"] == 140 and p2["rank_exact_count"] == 140, "panel2 rank != 140/140"),
        (p2["nullspace_exact_count"] == 140, "panel2 nullspace != 140/140"),
        (p2["all_keys_verified_count"] == 140, "panel2 verified != 140/140"),
        (p3["trials_3a"] == 28000, "panel3a trials != 28000"),
        (p3["max_abs_auc_dev_3a"] <= 0.007, "panel3a AUC outside [0.493, 0.507]"),
        (p3["max_mi_bc_3a"] <= 0.0002, "panel3a MI_bc > 0.0002 bits"),
        (p3["min_control_auc_3a"] >= 0.99, "panel3a affine control AUC < 0.99"),
        (p3["q0_verified"] == 112 and p3["q64_verified"] == 112, "panel3b rho != 112/112"),
        (0.88 <= p3["ratio_q64_over_q0"] <= 1.12, "panel3b q64/q0 ratio out of [0.88, 1.12]"),
        (abs(p3["welch_z_q64_vs_q0"]) < 2.0, "panel3b |Welch Z| >= 2.0"),
        (0.44 <= p3["q0_ols_slope"] <= 0.56 and 0.44 <= p3["q64_ols_slope"] <= 0.56, "panel3b OLS slope out of [0.44, 0.56]"),
        (p4["omdl_q16_verified_instances"] == 112 and p4["omdl_q16_verified_keys"] == 1904, "panel4 OMDL-q16 != 112/112 & 1904/1904"),
        (0.88 <= p4["omdl_q16_ratio_vs_q0"] <= 1.12, "panel4 OMDL-q16/q0 ratio out of [0.88, 1.12]"),
        (abs(p4["omdl_q16_welch_z_vs_q0"]) < 2.0, "panel4 OMDL-q16 |Welch Z| >= 2.0"),
        (0.44 <= p4["omdl_q16_ols_slope"] <= 0.56, "panel4 OMDL-q16 OLS slope out of [0.44, 0.56]"),
        (p4["interp_curves_tested"] == 28 and p4["interp_curves_recovered"] == 0, "panel4 interp_probe != 0/28"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = []
    in_block = False
    for ln in lean_text.splitlines():
        s = ln.strip()
        if s.startswith("/-"):
            in_block = True
        if in_block:
            if "-/" in s:
                in_block = False
            continue
        if s.startswith("--"):
            continue
        code_lines.append(ln)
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
                    f"Wave 88B verified: P1 CRT 24/24 (96/96 res) & Dep 84/84 (476/476 keys), "
                    f"P2 140/140 rank-q+1D-null+rec, P3A 28k trials max|AUC-0.5|={p3['max_abs_auc_dev_3a']:.4f} "
                    f"max_MI={p3['max_mi_bc_3a']:.6f}b, P3B q64/q0={p3['ratio_q64_over_q0']:.4f}x Z={p3['welch_z_q64_vs_q0']:+.3f}, "
                    f"P4 OMDL16/q0={p4['omdl_q16_ratio_vs_q0']:.4f}x (1904/1904 keys) interp=0/28, "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
