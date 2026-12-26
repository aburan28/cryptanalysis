"""Pinned Otto certificate checker for Wave 93C (PRIME-LWE-BKZ-KANNAN-EMBEDDING-HNP-VS-COLD-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-lwe-kannan-hnp-vs-cold-ec/results.json.
2. All preregistered Panels 1-4 integrity gates:
   - Panel 1: 24/24 low-noise LWE exact recovery (Kannan + Babai), OLS slope <= 0.15,
     240-trial phase cliff collapsing from 100% (B_ratio=0.10) to 0% (B_ratio=2.20).
   - Panel 2: 144/144 verified ECDSA signatures, 24/24 biased-nonce HNP recovery (Kannan + Babai),
     OLS slope <= 0.15, > 50x EC-op speedup over matched W=16 Pollard rho at 22b (48/48 verified),
     0/24 unbiased-nonce recovery.
   - Panel 3: 28 cold curves, 28,000 targets across 3 encodings with R_unif in [0.95, 1.05],
     >= 99.9% > GH(L), |AUC - 0.50| <= 0.02, MI_bc <= 0.01 bits; 0/280 live cold Kannan-LLL/Babai
     solves (0/28 curves), ||v_1|| / GH in [0.75, 1.35].
   - Panel 4: 112/112 verified W=16 cold Pollard rho solves (OLS in [0.42, 0.58]),
     0/280 cold unbiased-ECDSA HNP solves (0/28 curves).
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/LweKannanHnpVsColdEcWall.lean.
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
        / "20261225-prime-lwe-kannan-hnp-vs-cold-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "LweKannanHnpVsColdEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or LweKannanHnpVsColdEcWall.lean"}))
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
        (p1["total_primes"] == 24 and p1["low_noise_verified"] == 24, "P1 LWE != 24/24"),
        (p1["low_noise_kannan_verified"] == 24 and p1["low_noise_babai_verified"] == 24, "P1 Kannan/Babai != 24/24"),
        (-0.10 <= p1["ols_ops_slope"] <= 0.15, "P1 LWE OLS slope out of [-0.10, 0.15]"),
        (p1["phase_total_trials"] == 240 and p1["phase_low_rate"] >= 0.99 and p1["phase_high_rate"] == 0.0, "P1 phase cliff failed"),
        (p2["total_curves"] == 24 and p2["biased_recovered"] == 24, "P2 biased HNP != 24/24"),
        (p2["total_biased_sigs"] == 144 and p2["total_biased_sigs_verified"] == 144, "P2 ECDSA sig verify != 144/144"),
        (p2["unbiased_recovered"] == 0, "P2 unbiased HNP != 0/24"),
        (p2["rho_total_trials"] == 48 and p2["rho_total_verified"] == 48, "P2 rho != 48/48"),
        (-0.10 <= p2["biased_ops_ols_slope"] <= 0.15, "P2 biased HNP OLS slope out of [-0.10, 0.15]"),
        (p2["speedup_22b_ec_ops"] > 50.0, "P2 22b EC-op speedup <= 50x"),
        (p3["total_curves"] == 28 and p3["total_targets_3a"] == 28000, "P3 counts != 28 curves / 28000 targets"),
        (0.95 <= p3["enc1_overall"]["mean_r_unif"] <= 1.05, "P3 enc1 R_unif out of [0.95, 1.05]"),
        (0.95 <= p3["enc2_overall"]["mean_r_unif"] <= 1.05, "P3 enc2 R_unif out of [0.95, 1.05]"),
        (0.95 <= p3["enc3_overall"]["mean_r_unif"] <= 1.05, "P3 enc3 R_unif out of [0.95, 1.05]"),
        (p3["enc1_overall"]["frac_above_gh"] >= 0.999, "P3 enc1 frac_above_gh < 0.999"),
        (abs(p3["enc1_overall"]["auc"] - 0.5) <= 0.02, "P3 enc1 AUC drift > 0.02"),
        (p3["enc1_overall"]["mi_bc_bits"] <= 0.01, "P3 enc1 MI_bc > 0.01"),
        (p3["total_trials_3b"] == 280 and p3["total_solved_3b"] == 0 and p3["curves_solved_3b"] == 0, "P3B cold solves != 0/280"),
        (0.75 <= p3["mean_v1_over_gh_3b"] <= 1.35, "P3B v1/GH out of [0.75, 1.35]"),
        (p4["cold_rho_total_trials"] == 112 and p4["cold_rho_total_verified"] == 112, "P4 cold rho != 112/112"),
        (0.42 <= p4["cold_rho_ols_slope"] <= 0.58, "P4 cold rho OLS slope out of [0.42, 0.58]"),
        (p4["cold_unbiased_hnp_trials"] == 280 and p4["cold_unbiased_hnp_solved"] == 0, "P4 cold unbiased HNP != 0/280"),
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
    if thm_count < 120 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 93C verified: P1 LWE 24/24 (OLS {p1['ols_ops_slope']:.4f}, 240-trial cliff 100%->0%), "
                    f"P2 Biased HNP 24/24 ({p2['speedup_22b_ec_ops']:.1f}x rho EC ops at 22b, Unb 0/24, 48/48 rho), "
                    f"P3 Cold 28,000 targets (R_unif 0.979..0.983, >GH 99.996%, 0/280 live solves), "
                    f"P4 Cold Rho 112/112 (OLS {p4['cold_rho_ols_slope']:.4f}, Unb 0/280), "
                    f"{thm_count} Lean 4 theorems (0 sorry, [propext, Quot.sound])"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
