"""Pinned Otto certificate checker for Wave 53D (PRIME-HGJ-BCJ-REPRESENTATION-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-hgj-bcj-representation/results.json.
2. All preregistered Panel 1 & Panel 2 integrity gates:
   - Panel 1: 64/64 verified MITM, HGJ, and BCJ Subset-Sum solves on Z/2^b Z;
     MITM OLS slope in [0.47, 0.54], HGJ & BCJ slopes < 0.42, both beat MITM at b=24, 28.
   - Panel 2 smooth control: 8 curves (M in {16,32,64,128}), 32768/32768 (100.0%) survival.
   - Panel 2 prime audit: 24 prime-order curves (14..22b), all 4 pooled filters and all 24
     curves within |Z| < 2.5 of 1/R independence, overall mean R*survival in [0.95, 1.05].
   - Panel 2 E2E solves: 96/96 verified across BSGS, HGJ-nonhom, BCJ-nonhom, and W=16 rho;
     both non-homomorphic solvers scale >= 0.50 and lose to Pollard rho in ops30.
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/HgjBcjRepresentationObstruction.lean.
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
        / "20261225-prime-hgj-bcj-representation"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "HgjBcjRepresentationObstruction.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or HgjBcjRepresentationObstruction.lean",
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
    p1_bits = {row["b"]: row for row in d["panel1_by_bit"]}
    p2 = d["panel2_summary"]

    checks = [
        (p1["total_instances"] == 64, "panel1 total_instances != 64"),
        (p1["total_mitm_verified"] == 64, "panel1 mitm verified != 64"),
        (p1["total_hgj_verified"] == 64, "panel1 hgj verified != 64"),
        (p1["total_bcj_verified"] == 64, "panel1 bcj verified != 64"),
        (0.47 <= p1["mitm_ols"]["slope"] <= 0.54, "panel1 mitm slope out of [0.47, 0.54]"),
        (p1["hgj_ols"]["slope"] < 0.42, "panel1 hgj slope >= 0.42"),
        (p1["bcj_ols"]["slope"] < 0.42, "panel1 bcj slope >= 0.42"),
        (p1_bits[24]["ratio_mitm_over_hgj"] > 1.0, "panel1 hgj does not beat mitm at b=24"),
        (p1_bits[28]["ratio_mitm_over_hgj"] > 1.0, "panel1 hgj does not beat mitm at b=28"),
        (p1_bits[24]["ratio_mitm_over_bcj"] > 1.0, "panel1 bcj does not beat mitm at b=24"),
        (p1_bits[28]["ratio_mitm_over_bcj"] > 1.0, "panel1 bcj does not beat mitm at b=28"),
        (p2["smooth_curves"] == 8, "smooth_curves != 8"),
        (
            p2["smooth_total_trials"] == 32768 and p2["smooth_total_hits"] == 32768,
            "smooth control not 32768/32768",
        ),
        (abs(p2["smooth_min_survival"] - 1.0) < 1e-12, "smooth_min_survival != 1.0"),
        (p2["prime_curves"] == 24, "prime_curves != 24"),
        (p2["max_abs_z_filter_pooled"] < 2.5, "max_abs_z_filter_pooled >= 2.5"),
        (p2["max_abs_z_curve_pooled"] < 2.5, "max_abs_z_curve_pooled >= 2.5"),
        (p2["max_abs_z_filter_r"] < 2.5, "max_abs_z_filter_r >= 2.5"),
        (
            0.95 <= p2["overall_mean_r_times_survival"] <= 1.05,
            "overall_mean_r_times_survival outside [0.95, 1.05]",
        ),
        (p2["total_e2e_instances"] == 96, "total_e2e_instances != 96"),
        (p2["bsgs_total_verified"] == 96, "bsgs verified != 96"),
        (p2["hgj_fixed_total_verified"] == 96, "hgj_fixed verified != 96"),
        (p2["bcj_grow_total_verified"] == 96, "bcj_grow verified != 96"),
        (p2["rho_total_verified"] == 96, "rho verified != 96"),
        (p2["hgj_fixed_ols"]["slope"] >= 0.50, "hgj_fixed slope < 0.50"),
        (p2["bcj_grow_ols"]["slope"] >= 0.50, "bcj_grow slope < 0.50"),
        (
            p2["hgj_fixed_ols"]["ops30"] > p2["rho_ols"]["ops30"],
            "hgj_fixed ops30 <= rho ops30",
        ),
        (
            p2["bcj_grow_ols"]["ops30"] > p2["rho_ols"]["ops30"],
            "bcj_grow ops30 <= rho ops30",
        ),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln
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
                    f"Wave 53D verified: P1 64/64 (MITM={p1['mitm_ols']['slope']:.4f}, "
                    f"HGJ={p1['hgj_ols']['slope']:.4f}, BCJ={p1['bcj_ols']['slope']:.4f}), "
                    f"P2 smooth 32768/32768, prime 24 curves max|Z|={p2['max_abs_z_curve_pooled']:.3f}, "
                    f"96/96 E2E verified, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
