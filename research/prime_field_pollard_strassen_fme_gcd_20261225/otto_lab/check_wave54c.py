"""Pinned Otto certificate checker for Wave 54C (PRIME-POLLARD-STRASSEN-FME-GCD-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-pollard-strassen-fme-gcd/results.json.
2. All preregistered Panel 1 & Panel 2 integrity gates:
   - 20/20 balanced 24..40b semiprimes exact factor recovery, Pollard-Strassen OLS ops
     slope < 0.35 vs trial division in [0.47, 0.53], and 40b ops speedup > 1.0x.
   - 20/20 NTT-friendly 14..22b prime-order curves with 100% NTT-vs-schoolbook parity.
   - 120/120 matched ECDLP solves and 80/80 W=16 Pollard rho solves verified [k_rec]G==Q.
   - fme_bsgs_poly, fme_gcd_poly, and s3_fme_m2 all strictly slower than hash_bsgs and
     pollard_rho_w16 on 20/20 curves with OLS ops30 slopes >= 0.50; sub_sqrt_fme slope > 0.75.
   - Pollard rho O(1) memory < 2048 B and > 30,000 verified S_3(x_1,r,x_Q)==0 roots.
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/PollardStrassenFmeGcd.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-pollard-strassen-fme-gcd" / "results.json"
    lean_path = study_dir / "lean" / "PollardStrassenFmeGcd.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or PollardStrassenFmeGcd.lean"}))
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
    ols = p2["ols_ops30"]

    checks = [
        (p1["total_semiprimes"] == 20 and p1["verified_factors"] == 20, "panel1 factor recovery != 20/20"),
        (p1["ps_ops_ols"]["slope"] < 0.35, "panel1 ps_ops slope >= 0.35"),
        (0.47 <= p1["td_ops_ols"]["slope"] <= 0.53, "panel1 td_ops slope outside [0.47, 0.53]"),
        (p1["bits_40_mean_ops_speedup"] > 1.0, "panel1 40b ops speedup <= 1.0"),
        (p2["total_curves"] == 20 and p2["ntt_verified_curves"] == 20, "panel2 ntt curves != 20/20"),
        (p2["total_matched_solves"] == 120 and p2["total_matched_verified"] == 120, "matched solves != 120/120"),
        (p2["total_rho_solves"] == 80 and p2["total_rho_verified"] == 80, "rho solves != 80/80"),
        (p2["total_s3_roots_verified"] > 30000, "s3 verified roots <= 30000"),
        (p2["max_rho_peak_bytes"] < 2048, "rho peak bytes >= 2048"),
        (p2["fme_bsgs_slower_than_hash_and_rho"] == 20, "fme_bsgs not slower on 20/20 curves"),
        (p2["fme_gcd_slower_than_hash_and_rho"] == 20, "fme_gcd not slower on 20/20 curves"),
        (p2["s3_slower_than_hash_and_rho"] == 20, "s3_fme_m2 not slower on 20/20 curves"),
        (ols["fme_bsgs_poly"]["slope"] >= 0.50, "fme_bsgs slope < 0.50"),
        (ols["fme_gcd_poly"]["slope"] >= 0.50, "fme_gcd slope < 0.50"),
        (ols["s3_fme_m2"]["slope"] >= 0.50, "s3_fme_m2 slope < 0.50"),
        (ols["sub_sqrt_fme"]["slope"] > 0.75, "sub_sqrt_fme slope <= 0.75"),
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
    if thm_count < 35 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 54C verified: 20/20 semiprimes (PS slope {p1['ps_ops_ols']['slope']:.4f} vs TD {p1['td_ops_ols']['slope']:.4f}), "
                    f"20/20 NTT curves, 120/120 matched + 80/80 rho solves, {p2['total_s3_roots_verified']} S3 roots, "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
