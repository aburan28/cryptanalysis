"""Pinned Otto certificate checker for Wave 103C (EXP-PBMM-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-invalid-curve-bmm-twist-transfer-ec/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 24/24 BMM active + 24/24 rho verified, attacker OLS slope < 0.15,
     total OLS slope < 0.30, 22b attacker & total speedups > 10x.
   - Panel 2: 16/16 active x-only twist PH + 16/16 rho verified, max twist prime <= 19,
     attacker OLS slope < 0.15, 20-22b speedup > 5x.
   - Panel 3A: 28/28 gcd(N, #E^d) == 1, 28,000/28,000 targets on unique b-fiber (0 on other b),
     0/28 leaking curves (max |Z| < 3.5, mean AUC in [0.49, 0.51], mean MI_bc < 0.005 bits),
     0/28 cold perturbed solves.
   - Panel 3B: 112/112 W=16 negation Pollard rho verified solves, pooled OLS slope in [0.45, 0.55],
     peak RAM < 2048 B, |Welch Z| < 2.0 between smooth-twist and hard-twist cohorts.
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/InvalidCurveBmmTwistTransferEcWall.lean.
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
        / "20261225-prime-invalid-curve-bmm-twist-transfer-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "InvalidCurveBmmTwistTransferEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or InvalidCurveBmmTwistTransferEcWall.lean",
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
    p3 = d["panel3_summary"]

    checks = [
        (p1["total_curves"] == 24 and p1["bmm_verified"] == 24 and p1["rho_verified"] == 24, "panel1 verification != 24/24"),
        (p1["bmm_attacker_ops30_ols"]["slope"] < 0.15, "panel1 bmm attacker slope >= 0.15"),
        (p1["bmm_total_ops30_ols"]["slope"] < 0.30, "panel1 bmm total slope >= 0.30"),
        (p1["bits22_mean_speedup_attacker_ops30"] > 10.0, "panel1 22b attacker speedup <= 10x"),
        (p1["bits22_mean_speedup_total_ops30"] > 10.0, "panel1 22b total speedup <= 10x"),
        (p2["total_curves"] == 16 and p2["twist_verified"] == 16 and p2["rho_verified"] == 16, "panel2 verification != 16/16"),
        (p2["max_twist_prime_factor"] <= 19, "panel2 twist not 19-smooth"),
        (p2["twist_attacker_ops30_ols"]["slope"] < 0.15, "panel2 twist attacker slope >= 0.15"),
        (p2["bits20_22_mean_speedup_attacker_ops30"] > 5.0, "panel2 20-22b speedup <= 5x"),
        (p3["total_curves"] == 28 and p3["gcd_coprime_curves"] == 28, "panel3A gcd_coprime != 28/28"),
        (p3["total_cold_targets"] == 28000 and p3["unique_b_fiber_targets"] == 28000 and p3["other_b_fiber_targets"] == 0, "panel3A b-fiber != 28000/28000"),
        (p3["leaking_curves"] == 0 and p3["cold_perturbed_solves"] == 0, "panel3A leaks or cold solves > 0"),
        (0.49 <= p3["mean_perturbed_auc"] <= 0.51, "panel3A mean AUC outside [0.49, 0.51]"),
        (p3["mean_perturbed_mi_bc_bits"] < 0.005, "panel3A mean MI_bc >= 0.005"),
        (p3["max_abs_z_perturbed"] < 3.5, "panel3A max |Z| >= 3.5"),
        (p3["rho_solves_total"] == 112 and p3["rho_solves_verified"] == 112, "panel3B rho solves != 112/112"),
        (0.45 <= p3["rho_pooled_ops30_ols"]["slope"] <= 0.55, "panel3B pooled rho slope outside [0.45, 0.55]"),
        (p3["rho_max_peak_bytes"] < 2048, "panel3B rho peak bytes >= 2048"),
        (abs(p3["welch_z_curve_ops"]) < 2.0 and abs(p3["welch_z_ops30"]) < 2.0, "panel3B |Welch Z| >= 2.0"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    # Strip /- ... -/ block/doc comments, -- line comments, and #print axioms diagnostics
    no_blocks = re.sub(r"/\-.*?\-/", "", lean_text, flags=re.S)
    code_lines = [
        re.sub(r"--.*$", "", ln)
        for ln in no_blocks.splitlines()
        if not ln.strip().startswith("#print axioms")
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
                    f"Wave 103C verified: P1 BMM 24/24 (att slope {p1['bmm_attacker_ops30_ols']['slope']:.4f}, 22b {p1['bits22_mean_speedup_attacker_ops30']:.1f}x), "
                    f"P2 x-only twist 16/16 (slope {p2['twist_attacker_ops30_ols']['slope']:.4f}, 20-22b {p2['bits20_22_mean_speedup_attacker_ops30']:.1f}x), "
                    f"P3A 28/28 gcd=1, 28000/28000 b-fiber, 0/28 leaks (max|Z| {p3['max_abs_z_perturbed']:.2f}), "
                    f"P3B 112/112 rho (slope {p3['rho_pooled_ops30_ols']['slope']:.4f}, Welch Z {p3['welch_z_curve_ops']:.3f}, {p3['rho_max_peak_bytes']} B), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
