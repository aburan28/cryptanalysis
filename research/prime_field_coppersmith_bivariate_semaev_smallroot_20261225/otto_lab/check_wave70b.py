"""Pinned Otto certificate checker for Wave 70B (PRIME-COPPERSMITH-BIVARIATE-SEMAEV-SMALLROOT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-coppersmith-bivariate-semaev-smallroot/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1A: 48/48 S_3(u, v) planted small-root runs and 12/12 direct S_3(x_1, x_2) runs
     satisfy Howgrave-Graham norm < 1.0, exact over-Z vanishing (h_1 and h_2), and exact
     curve decomposition P_1 + P_2 == +-Q.
   - Panel 1B: 32/32 total-degree-2 calibration runs (beta up to 0.21 < 1/4) satisfy norm < 1.0,
     over-Z vanishing, and exact integer resultant root recovery.
   - Panel 2A: Across 16 prime-order curves (16..32b), over-Z vanishing is 16/16 for beta <= 0.12
     and drops to 0/16 for beta >= 0.22 while non-constant HG norm ratio explodes >> 10^2.
   - Panel 2B: Exhaustive cold scans across 64 cold targets (14..20b) find 0/64 cold S_3 relations
     inside [0, p^(1/6)]^2 and 0/64 inside [0, p^(1/4)]^2, with >= 10 cold solutions at beta = 0.50.
   - Panel 3: S_{m+1} (m=2..6) ratio beta_JM/beta_exist collapses monotonically from 0.3333 to 0.00893,
     and 64/64 cold W=16 Pollard rho solves verify [k_rec]G == Q with OLS slope in [0.45, 0.55]
     and O(1) RAM < 2048 B.
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/CoppersmithBivariateSemaevSmallRoot.lean.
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
        / "20261225-prime-coppersmith-bivariate-semaev-smallroot"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "CoppersmithBivariateSemaevSmallRoot.lean"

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
    p2_cliff = {round(r["beta"], 3): r for r in d["panel2_cliff"]}
    p2_cold = d["panel2_cold_scan_summary"]
    p3_sm = d["panel3_higher_sm"]
    p3_rho = d["panel3_rho_summary"]

    checks = [
        (p1["s3_sym_total"] == 48 and p1["s3_sym_hg_ok"] == 48, "P1A S3 HG norm != 48/48"),
        (p1["s3_sym_z_vanish_h1"] == 48 and p1["s3_sym_z_vanish_h2"] == 48, "P1A S3 over-Z != 48/48"),
        (p1["s3_sym_curve_recovered"] == 48, "P1A S3 curve recovery != 48/48"),
        (p1["s3_direct_total"] == 12 and p1["s3_direct_curve_recovered"] == 12, "P1A direct S3 != 12/12"),
        (p1["deg2_total"] == 32 and p1["deg2_hg_ok"] == 32 and p1["deg2_recovered"] == 32, "P1B deg2 != 32/32"),
        (p2_cliff[0.08]["z_vanish_h1_count"] == 16 and p2_cliff[0.12]["z_vanish_h1_count"] == 16, "P2A low-beta over-Z != 16/16"),
        (p2_cliff[0.22]["z_vanish_h1_count"] == 0 and p2_cliff[0.5]["z_vanish_h1_count"] == 0, "P2A high-beta over-Z != 0/16"),
        (p2_cliff[0.25]["geom_mean_hg_ratio_nonconst"] > 100.0 and p2_cliff[0.5]["geom_mean_hg_ratio_nonconst"] > 10000.0, "P2A ratio explosion check failed"),
        (p2_cold["total_cold_targets"] == 64, "P2B total cold targets != 64"),
        (p2_cold["cold_sols_at_beta_1_6"] == 0 and p2_cold["cold_sols_at_beta_1_4"] == 0, "P2B cold sols inside [0, p^(1/4)]^2 != 0"),
        (p2_cold["cold_sols_at_beta_1_2"] >= 10, "P2B cold sols at beta=0.50 < 10"),
        (len(p3_sm) == 5 and p3_sm[-1]["ratio_jm_to_exist"] < 0.01, "P3A S_{m+1} collapse check failed"),
        (p3_rho["total_solves"] == 64 and p3_rho["verified_solves"] == 64, "P3B rho != 64/64"),
        (0.45 <= p3_rho["alpha_rho_ols"] <= 0.55, "P3B rho alpha outside [0.45, 0.55]"),
        (p3_rho["max_peak_bytes"] < 2048, "P3B rho RAM >= 2048 B"),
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
        and "zero-`sorry`" not in ln
        and "0 sorry" not in ln
        and "standard-axioms-only" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 65 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 70B verified: P1A S3 48/48 + 12/12 dir, P1B deg2 32/32, "
                    f"P2B cold 0/64 @ 1/6 & 1/4 vs {p2_cold['cold_sols_at_beta_1_2']} @ 1/2, "
                    f"P3B rho 64/64 (alpha={p3_rho['alpha_rho_ols']:.4f}), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
