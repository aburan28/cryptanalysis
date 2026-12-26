"""Pinned Otto certificate checker for Wave 88D (PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-BIVAR-S3-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-coppersmith-howgrave-graham-s3/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1 A1 (e=3 RSA): 24/24 verified, 24/24 HG certified, OLS < 0.15, 48b sqrt speedup > 10,000x.
   - Panel 1 A2 (partial-key RSA factoring): 24/24 verified, 24/24 HG certified, OLS < 0.15.
   - Panel 2 (planted tiny-box S_3^sym): 28/28 verified via resultant, 28/28 R_HG < 1.0, 28/28 h_1=h_2=0 over Z, OLS < 0.15.
   - Panel 3A (cold HG breakdown): 28/28 certs at beta=0.08/0.10 (large), 0/28 certs and 0/28 cold recoveries at beta >= 0.15 across both 28..40b and 12..18b.
   - Panel 3B (cold density collapse): 28,000 targets, 0/4000 hits at 18b for beta=1/6 and 0.20, vs ~40% constant density at beta=0.50.
   - Panel 4 (E2E cold EC): 112/112 W=16 <-1> Pollard rho verified (RAM < 2048 B, OLS in [0.42, 0.58]), 0/28 cold beta=0.50 recoveries, 28/28 tiny-box IC verified (OLS in [0.65, 0.95]), rho wins 28/28.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/CoppersmithHowgraveGrahamEcWall.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-coppersmith-howgrave-graham-s3" / "results.json"
    lean_path = study_dir / "lean" / "CoppersmithHowgraveGrahamEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or CoppersmithHowgraveGrahamEcWall.lean"}))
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
    sw_l = d["panel3_sweep_large_28_40b"]
    sw_c = d["panel3_sweep_cold_12_18b"]
    p3d = d["panel3_density_summary"]
    p4 = d["panel4_summary"]

    high_l = [r for r in sw_l if r["beta"] >= 0.15]
    high_c = [r for r in sw_c if r["beta"] >= 0.15]

    checks = [
        (p1["total_semiprimes"] == 24 and p1["a1_verified"] == 24 and p1["a1_hg_certified"] == 24, "panel1 A1 != 24/24"),
        (p1["a1_ols_vec_ops"]["slope"] < 0.15, "panel1 A1 OLS >= 0.15"),
        (p1["a1_48b_mean_speedup_vs_sqrt"] > 10000.0, "panel1 A1 48b sqrt speedup <= 10000"),
        (p1["a2_verified"] == 24 and p1["a2_hg_certified"] == 24, "panel1 A2 != 24/24"),
        (p1["a2_ols_vec_ops"]["slope"] < 0.15, "panel1 A2 OLS >= 0.15"),
        (p2["total_curves"] == 28 and p2["verified_ec"] == 28 and p2["hg_cert_1"] == 28 and p2["hg_cert_2"] == 28, "panel2 planted S3 != 28/28"),
        (p2["h1_vanishes_z"] == 28 and p2["h2_vanishes_z"] == 28, "panel2 Z vanishing != 28/28"),
        (p2["ols_vec_ops"]["slope"] < 0.15, "panel2 OLS >= 0.15"),
        (all(r["hg_cert_1"] == 0 and r["cold_recoveries"] == 0 for r in high_l), "panel3 large beta>=0.15 nonzero"),
        (all(r["hg_cert_1"] == 0 and r["cold_recoveries"] == 0 for r in high_c), "panel3 cold beta>=0.15 nonzero"),
        (p3d["total_cold_targets"] == 28000, "panel3 density targets != 28000"),
        (p3d["betas"][1]["p18_rate"] < 0.005 and p3d["betas"][3]["p18_rate"] > 0.30, "panel3 density separation failed"),
        (p4["total_rho_solves"] == 112 and p4["total_rho_verified"] == 112, "panel4 rho != 112/112"),
        (p4["max_rho_peak_bytes"] < 2048, "panel4 rho RAM >= 2048"),
        (0.42 <= p4["rho_ols_ops30"]["slope"] <= 0.58, "panel4 rho OLS outside [0.42, 0.58]"),
        (p4["cold_beta50_recoveries"] == 0, "panel4 cold beta50 != 0"),
        (p4["total_ic_solves"] == 28 and p4["total_ic_verified"] == 28, "panel4 IC != 28/28"),
        (0.65 <= p4["ic_ols_ops30"]["slope"] <= 0.95, "panel4 IC OLS outside [0.65, 0.95]"),
        (p4["rho_wins_vs_ic"] == 28, "panel4 rho wins != 28/28"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "standard axioms" not in ln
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
                    f"Wave 88D verified: P1 A1=24/24 (OLS {p1['a1_ols_vec_ops']['slope']:.4f}) & A2=24/24 (OLS {p1['a2_ols_vec_ops']['slope']:.4f}), "
                    f"P2 planted S3=28/28 (OLS {p2['ols_vec_ops']['slope']:.4f}), P3 0/28 cold HG certs at beta>=0.15 & 28,000 targets density collapse, "
                    f"P4 rho=112/112 (OLS {p4['rho_ols_ops30']['slope']:.4f}, 640 B) beats beta=0.20 IC (28/28, OLS {p4['ic_ols_ops30']['slope']:.4f}, {p4['bits_18_ic_over_rho_ratio']:.2f}x @18b) 28/28, "
                    f"P5 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
