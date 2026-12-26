"""Pinned Otto certificate checker for Wave 90C
(PRIME-DUAL-EC-DRBG-TRAPDOOR-ECLCG-VS-COLD-ECDLP-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-dual-ec-trapdoor-eclcg-wall/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 24/24 Dual_EC trapdoor state recoveries, 240/240 future outputs,
     24/24 cold rho solves, OLS(lifts) < 0.12, OLS(ecops) < 0.12, 22b speedup >= 10x.
   - Panel 2: 28/28 EC-LCG S_3 state recoveries, 280/280 future outputs,
     336/336 exact S_3 checks, OLS(s3_evals) < 0.12, OLS(ec_ops) < 0.12.
   - Panel 3: 28,000 cold Dual_EC pairs & 28,000 cold 16-state EC-LCG prefixes,
     0/28 cold Dual_EC recoveries (vs 28/28 & AUC=1.0000 with trapdoor),
     0/28 cold EC-LCG seed recoveries, max cold MI_bc <= 0.0002 bits, max |Z_AUC| < 2.5.
   - Panel 4: 112/112 cold W=16 <-1>-rho & 112/112 16-prefix-seeded rho solves,
     OLS slopes in [0.42, 0.58], |Welch Z(S)| < 2.0, |Welch Z(log ops)| < 2.0,
     0/28 cold no-trapdoor recoveries.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/DualEcTrapdoorEclcgWall.lean.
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
        / "20261225-prime-dual-ec-trapdoor-eclcg-wall"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "DualEcTrapdoorEclcgWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or DualEcTrapdoorEclcgWall.lean",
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
    p4 = d["panel4_summary"]

    max_abs_z_3a = max(abs(m["auc_z"]) for m in d["panel3a_dual_ec_metrics"])
    max_abs_z_3b = max(abs(m["auc_z"]) for m in d["panel3b_eclcg_metrics"])

    checks = [
        (p1["total_curves"] == 24 and p1["states_recovered"] == 24, "panel1 state recovery != 24/24"),
        (p1["future_matches"] == 240 and p1["future_total"] == 240, "panel1 future prediction != 240/240"),
        (p1["cold_rho_verified"] == 24, "panel1 cold rho != 24/24"),
        (p1["ols_slope_valid_lifts"] < 0.12 and p1["ols_slope_backdoor_ec_ops"] < 0.12, "panel1 backdoor OLS >= 0.12"),
        (p1["speedup_22b_lifts"] >= 500.0 and p1["speedup_22b_ecops"] >= 10.0, "panel1 22b speedup below floor"),
        (p2["total_curves"] == 28 and p2["states_recovered"] == 28, "panel2 EC-LCG recovery != 28/28"),
        (p2["future_matches"] == 280 and p2["future_total"] == 280, "panel2 EC-LCG future != 280/280"),
        (p2["s3_ground_checks_passed"] == 336 and p2["s3_ground_checks_total"] == 336, "panel2 S_3 check failed"),
        (p2["ols_slope_s3_evals"] < 0.12 and p2["ols_slope_ec_ops"] < 0.12, "panel2 OLS >= 0.12"),
        (p3["total_dual_ec_pairs"] == 28000 and p3["total_eclcg_seeds"] == 28000, "panel3 sample count mismatch"),
        (p3["cold_dual_ec_recoveries"] == 0 and p3["trapdoor_dual_ec_recoveries"] == 28, "panel3a recovery mismatch"),
        (p3["trapdoor_dual_ec_auc"] >= 0.999999, "panel3a trapdoor AUC < 1.0"),
        (p3["cold_dual_ec_max_mi_bc_bits"] <= 0.0002 and max_abs_z_3a < 2.5, "panel3a cold leakage gate failed"),
        (p3["cold_eclcg_seed_recoveries"] == 0, "panel3b cold seed recovery != 0"),
        (p3["cold_eclcg_max_mi_bc_bits"] <= 0.0002 and max_abs_z_3b < 2.5, "panel3b cold leakage gate failed"),
        (p4["cold_rho_verified"] == 112 and p4["seeded_rho_verified"] == 112, "panel4 rho verified != 112/112"),
        (0.42 <= p4["cold_rho_ols_slope"] <= 0.58 and 0.42 <= p4["seeded_rho_ols_slope"] <= 0.58, "panel4 rho OLS out of [0.42, 0.58]"),
        (abs(p4["welch_z_s"]) < 2.0 and abs(p4["welch_z_log_ops"]) < 2.0, "panel4 Welch |Z| >= 2.0"),
        (p4["cold_dual_ec_no_trapdoor_recoveries"] == 0, "panel4 cold Dual_EC probe != 0/28"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    no_blocks = re.sub(r"/-[\s\S]*?-/", "", lean_text)
    code_lines = [ln for ln in no_blocks.splitlines() if not ln.strip().startswith("--")]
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
                    f"Wave 90C verified: P1 24/24 Dual_EC backdoor (240/240 pred, OLS={p1['ols_slope_backdoor_ec_ops']:.3f}, "
                    f"22b={p1['speedup_22b_lifts']:.0f}x lifts / {p1['speedup_22b_ecops']:.1f}x ecops), "
                    f"P2 28/28 EC-LCG S_3 (280/280 pred, OLS={p2['ols_slope_ec_ops']:.3f}), "
                    f"P3 0/28 cold Dual_EC & 0/28 cold EC-LCG (max MI_bc={max(p3['cold_dual_ec_max_mi_bc_bits'], p3['cold_eclcg_max_mi_bc_bits']):.6f} bits), "
                    f"P4 112/112+112/112 rho (ratio={p4['seeded_over_cold_ratio']:.3f}x, Welch Z={p4['welch_z_s']:+.2f}), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
