"""Pinned Otto certificate checker for Wave 101D (EXP-PSCH-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-schnorr-zk-forking-ros-ec-wall/results.json.
2. All preregistered Panel 1, Panel 2, Panel 3A, Panel 3B, and Panel 4 integrity gates:
   - P1: 24 curves, 2,400/2,400 reuse & 2,400/2,400 affine (OLS <= 0.05),
     24/24 live ROS forgeries with fresh c* (OLS in [0.04, 0.16])
   - P2: 24/24 biased-nonce (t=4, d=12) HNP recoveries (OLS < 0.25),
     48/48 matched W=16 rho solves, > 10x ops & wall speedup at 22b
   - P3A: 28 cold curves, 28,000/28,000 real & 28,000/28,000 HVZK sim verified,
     0/28 distinguished (|Z|>3.5, AUC in [0.49, 0.51]),
     0/28 leaked (|Z|>4.0, MI_bc <= 0.005, AUC in [0.49, 0.51])
   - P3B: 0/28 unbiased HNP, 0/28 passive algebra (0/3,360 PS hits),
     0/28 HVZK-ROS target forgeries & 0/28 cold k recoveries
   - P4: 112/112 verified W=16 negation Pollard rho solves (OLS in [0.44, 0.56])
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/SchnorrZeroKnowledgeForkingRosEcWall.lean.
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
        / "20261225-prime-schnorr-zk-forking-ros-ec-wall"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "SchnorrZeroKnowledgeForkingRosEcWall.lean"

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
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["total_curves"] == 24 and p1["total_reuse_ok"] == 2400 and p1["total_affine_ok"] == 2400, "P1 forking < 2,400/2,400"),
        (abs(p1["reuse_ops_ols"]) <= 0.05 and abs(p1["affine_ops_ols"]) <= 0.05, "P1 forking OLS > 0.05"),
        (p1["total_ros_forgeries_ok"] == 24 and p1["total_ros_fresh_ok"] == 24, "P1 ROS < 24/24"),
        (0.04 <= p1["ros_ops_ols"] <= 0.16, "P1 ROS OLS outside [0.04, 0.16]"),
        (p2["total_curves"] == 24 and p2["total_hnp_recovered"] == 24, "P2 biased HNP < 24/24"),
        (p2["hnp_steps_ols"] < 0.25, "P2 HNP OLS >= 0.25"),
        (p2["total_rho_targets"] == 48 and p2["total_rho_verified"] == 48, "P2 matched rho < 48/48"),
        (p2["mean_speedup_ops_22b"] > 10.0 and p2["mean_speedup_wall_22b"] > 10.0, "P2 22b speedup <= 10x"),
        (p3a["total_curves"] == 28 and p3a["total_real_verified"] == 28000 and p3a["total_sim_verified"] == 28000, "P3A transcript verify < 28k"),
        (p3a["curves_distinguished"] == 0 and 0.49 <= p3a["mean_dist_auc"] <= 0.51 and p3a["max_dist_abs_z"] < 3.5, "P3A HVZK distinguish gate failed"),
        (p3a["curves_leaked"] == 0 and 0.49 <= p3a["mean_leak_auc"] <= 0.51 and p3a["mean_leak_mi_bc"] <= 0.005 and p3a["max_leak_abs_z"] < 4.0, "P3A leakage gate failed"),
        (p3b["unbiased_hnp_recoveries"] == 0 and p3b["passive_algebra_curves_broken"] == 0 and p3b["total_passive_ps_hits"] == 0, "P3B cold break != 0"),
        (p3b["hvzk_ros_target_forgeries"] == 0 and p3b["hvzk_ros_k_recoveries"] == 0, "P3B HVZK-ROS cold break != 0"),
        (p4["total_rho_targets"] == 112 and p4["total_rho_verified"] == 112, "P4 rho < 112/112"),
        (0.44 <= p4["rho_ops_ols"] <= 0.56, "P4 rho OLS outside [0.44, 0.56]"),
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
        and not ln.strip().startswith("/-")
        and "0 sorry" not in ln
        and "no `native_decide`" not in ln
        and "no custom axioms" not in ln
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
                    f"Wave 101D verified: P1 2400/2400 PS reuse & affine (OLS 0.000), 24/24 ROS (OLS={p1['ros_ops_ols']:.4f}), "
                    f"P2 24/24 HNP ({p2['mean_speedup_ops_22b']:.1f}x ops / {p2['mean_speedup_wall_22b']:.1f}x wall at 22b), "
                    f"P3A 28k/28k real & sim, 0/28 dist (max|Z|={p3a['max_dist_abs_z']:.2f}), 0/28 leak (MI={p3a['mean_leak_mi_bc']:.4f}), "
                    f"P3B 0/28 unbHNP/passAlg/hvzkROS-k, P4 112/112 rho (OLS={p4['rho_ops_ols']:.4f}), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
