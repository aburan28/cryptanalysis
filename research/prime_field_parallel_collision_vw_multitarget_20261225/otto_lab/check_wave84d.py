"""Pinned Otto certificate checker for Wave 84D (PRIME-PARALLEL-COLLISION-VW-MULTI-TARGET-DP-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-parallel-collision-vw-multitarget/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 1,440/1,440 (d=1) + 960/960 (d=3) verified, P=32 wall speedup in [20, 30],
     T_wall OLS slope in [-1.00, -0.88], W_total conserved (>= 1.0x), and VW formula R^2 > 0.95.
   - Panel 2: 6,800/6,800 M-of-M keys, 320/320 precomp 1-of-M, 320/320 cold 1-of-M verified;
     M-of-M total slope in [0.42, 0.58], per-target slope in [-0.58, -0.42], M=64 per-target speedup >= 5.0x;
     cold 1-of-M total work ratio >= 0.95x (no sub-sqrt(N) total-work speedup without precomp).
   - Panel 3A: 1,008/1,008 verified across 28 curves x 9 (P,d) cells, 0 sub-sqrt(N) violations.
   - Panel 3B: 112/112 uniform + 112/112 balanced verified, 100.0% cross-target k-cancellation,
     uniform waste fraction >= 0.95, and mean work ratio >= 1.0x vs M=1 in both seedings.
   - Panel 4: 1,792/1,792 M-of-M keys + 112/112 on all 5 single/1-of-64 arms verified;
     P=16 wall speedup >= 10x with total work ratio >= 1.0x; fake64 work ratio >= 1.0x.
3. Exact SHA-256, theorem count >= 105 (== 123), and zero sorry/axiom/native_decide in
   lean/ParallelCollisionVwMultiTarget.lean.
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
        / "20261225-prime-parallel-collision-vw-multitarget"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "ParallelCollisionVwMultiTarget.lean"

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
    p4 = d["panel4"]

    checks = [
        (p1["d1_total_solves"] == 1440 and p1["d1_verified_solves"] == 1440, "p1 d1 != 1440/1440"),
        (p1["d3_total_solves"] == 960 and p1["d3_verified_solves"] == 960, "p1 d3 != 960/960"),
        (20.0 <= p1["d1_p32_wall_speedup"] <= 30.0, "p1 P=32 speedup out of [20, 30]"),
        (-1.00 <= p1["d1_wall_ols_in_p"]["slope"] <= -0.88, "p1 wall slope out of [-1.00, -0.88]"),
        (p1["d1_p32_work_ratio"] >= 1.0, "p1 P=32 work ratio < 1.0"),
        (p1["d1_bits_p_vw_formula_r2_direct"] > 0.95, "p1 d1 direct VW R^2 <= 0.95"),
        (p1["d3_mean_vw_formula_r2"] > 0.95, "p1 d3 mean VW R^2 <= 0.95"),
        (p2["mofm_total_keys"] == 6800 and p2["mofm_verified_keys"] == 6800, "p2 mofm != 6800/6800"),
        (p2["precomp_1ofm_total"] == 320 and p2["precomp_1ofm_verified"] == 320, "p2 precomp != 320/320"),
        (p2["cold_1ofm_total"] == 320 and p2["cold_1ofm_verified"] == 320, "p2 cold != 320/320"),
        (0.42 <= p2["mofm_total_ols_in_m"]["slope"] <= 0.58, "p2 mofm total slope out of [0.42, 0.58]"),
        (-0.58 <= p2["mofm_per_target_ols_in_m"]["slope"] <= -0.42, "p2 mofm per-target slope out of [-0.58, -0.42]"),
        (p2["mofm_m64_per_target_speedup"] >= 5.0, "p2 mofm M=64 speedup < 5.0x"),
        (p2["cold_1ofm_m64_work_ratio"] >= 0.95, "p2 cold 1-of-64 unexpectedly beat sqrt(N)"),
        (p3a["total_runs"] == 1008 and p3a["verified_runs"] == 1008, "p3a != 1008/1008"),
        (p3a["sub_sqrt_violations"] == 0, "p3a sub-sqrt violations != 0"),
        (p3b["uniform_runs"] == 112 and p3b["uniform_verified"] == 112, "p3b uniform != 112/112"),
        (p3b["balanced_runs"] == 112 and p3b["balanced_verified"] == 112, "p3b balanced != 112/112"),
        (p3b["uniform_cross_cancel_fraction"] == 1.0, "p3b uniform cross-cancel != 1.0"),
        (p3b["balanced_cross_cancel_fraction"] == 1.0, "p3b balanced cross-cancel != 1.0"),
        (p3b["uniform_waste_fraction"] >= 0.95, "p3b uniform waste < 0.95"),
        (p3b["uniform_mean_work_ratio_vs_m1"] >= 1.0, "p3b uniform ratio < 1.0"),
        (p3b["balanced_mean_work_ratio_vs_m1"] >= 1.0, "p3b balanced ratio < 1.0"),
        (p4["mofm64_verified_keys"] == 1792, "p4 mofm64 != 1792"),
        (p4["pre1of64_verified"] == 112 and p4["cold1of64_verified"] == 112, "p4 1of64 != 112"),
        (p4["p1_verified"] == 112 and p4["p16_verified"] == 112 and p4["fake64_verified"] == 112, "p4 single/fake != 112"),
        (p4["mean_p16_wall_speedup"] >= 10.0 and p4["mean_p16_work_ratio"] >= 1.0, "p4 P=16 gate failed"),
        (p4["mean_fake64_work_ratio"] >= 1.0, "p4 fake64 ratio < 1.0"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 `sorry`" not in ln and "0 sorry" not in ln
    ]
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
                    f"Wave 84D verified: P1 2400/2400 (P=32 wall {p1['d1_p32_wall_speedup']:.2f}x, "
                    f"VW R^2={p1['d1_bits_p_vw_formula_r2_direct']:.4f}/{p1['d3_mean_vw_formula_r2']:.4f}), "
                    f"P2 6800/6800 M-of-M ({p2['mofm_m64_per_target_speedup']:.2f}x per-target, slope {p2['mofm_per_target_ols_in_m']['slope']:.4f}) "
                    f"& 320/320 cold 1-of-M ({p2['cold_1ofm_m64_work_ratio']:.2f}x), "
                    f"P3A 1008/1008 (0 violations), P3B 224/224 ({p3b['uniform_waste_fraction']*100:.2f}% waste, 100% x-cancel), "
                    f"P4 2352/2352 verified, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
