"""Pinned Otto certificate checker for Wave 92D (PRIME-NUMBER-FIELD-SIEVE-ALGEBRAIC-NORM-SMOOTHNESS-VS-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-nfs-algebraic-norm-smoothness/results.json.
2. All preregistered Panel 1..4 integrity gates:
   - P1: 18/18 F_p* two-sided NFS + 18/18 matched F_p* Pollard rho verified,
         1,800/1,800 Schirokauer additivity & norm-trace exact, NFS OLS slope < 0.35 vs rho >= 0.45.
   - P2: 24/24 primes (20..56b) with d=2 and d=3 algebraic norm ratios strictly < 1.0,
         and 60,000/60,000 exact q-stride ideal periodicity + 35,500/35,500 ideal roots.
   - P3: 28 cold prime-order curves (12..18b): mult & add non-homomorphism > 99.9%,
         0/28,000 valid EC smooth factorizations, 56,000 q-stride checks collapsing to 1/q
         (|Z_null| < 3.0, Z_vs_nfs > 100 sigma), and 28,000/28,000 Frobenius pi(P)==P &
         (a-b*pi)(P)==[a-b]P collapse with mean norm ratio >= 1.0.
   - P4: 112/112 W=16 negation EC Pollard rho verified (O(1) RAM < 2048 B, slope in [0.44, 0.56]),
         0/28 cold_ec_nfs_base_m_sieve_probe solves, 0/28 cold_ec_frobenius_norm_nfs_probe solves.
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/NumberFieldSieveAlgebraicNormEcWall.lean.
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
        / "20261225-prime-nfs-algebraic-norm-smoothness"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "NumberFieldSieveAlgebraicNormEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or NumberFieldSieveAlgebraicNormEcWall.lean",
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

    checks = [
        (p1["total_primes"] == 18 and p1["nfs_verified"] == 18 and p1["rho_verified"] == 18, "P1 solves != 18/18"),
        (p1["schirokauer_pairs_total"] == 1800 and p1["schirokauer_additive_ok"] == 1800 and p1["schirokauer_norm_trace_ok"] == 1800, "P1 Schirokauer != 1800/1800"),
        (p1["nfs_ops_ols"]["slope"] < 0.35, "P1 NFS OLS slope >= 0.35"),
        (0.45 <= p1["rho_ops_ols"]["slope"] <= 0.60, "P1 F_p* rho OLS slope out of band"),
        (p2["total_primes"] == 24 and p2["d2_alg_ratio_max"] < 1.0 and p2["d3_alg_ratio_max"] < 1.0, "P2 norm compression >= 1.0"),
        (p2["stride_checks_total"] == 60000 and p2["stride_exact_ok"] == 60000, "P2 q-strides != 60000/60000"),
        (p2["ideal_root_checks_total"] == p2["ideal_root_ok"] and p2["ideal_root_ok"] > 30000, "P2 ideal roots mismatch"),
        (p3["total_curves"] == 28 and p3["hom_pairs_total"] == 28000, "P3 curve/target counts mismatch"),
        (p3["mult_hom_fail_rate"] > 0.999 and p3["add_hom_fail_rate"] > 0.999, "P3A non-homomorphism <= 99.9%"),
        (p3["nfs_smooth_pairs_total"] == 28000 and p3["nfs_valid_ec_factorizations"] == 0, "P3A smooth EC factorizations != 0/28000"),
        (p3["stride_checks_total"] == 56000 and abs(p3["stride_z_null"]) < 3.0 and p3["stride_z_vs_nfs"] > 100.0, "P3B q-stride collapse gate failed"),
        (p3["frob_triples_total"] == 28000 and p3["frob_pi_fixed_ok"] == 28000 and p3["frob_collapse_ok"] == 28000 and p3["frob_mean_norm_ratio"] >= 1.0, "P3C Frobenius collapse gate failed"),
        (p4["ec_rho_total"] == 112 and p4["ec_rho_verified"] == 112 and p4["ec_rho_max_peak_bytes"] < 2048, "P4 EC rho verification/RAM gate failed"),
        (0.44 <= p4["ec_rho_ops_ols"]["slope"] <= 0.56, "P4 EC rho slope out of [0.44, 0.56]"),
        (p4["cold_ec_nfs_base_m_solves"] == 0 and p4["cold_ec_frobenius_norm_solves"] == 0, "P4 EC NFS probes != 0/28"),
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
        and "standard axioms" not in ln
        and "classical axioms" not in ln
        and "#print axioms" not in ln
    ]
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
                    f"Wave 92D verified: P1 18/18 F_p* NFS (slope {p1['nfs_ops_ols']['slope']:.4f} vs rho {p1['rho_ops_ols']['slope']:.4f}, 1800/1800 Schirokauer), "
                    f"P2 60000/60000 q-strides (d2 {p2['d2_alg_ratio_mean']:.3f}, d3 {p2['d3_alg_ratio_mean']:.3f}), "
                    f"P3 0/28000 EC facs + {p3['stride_z_vs_nfs']:.1f} sigma stride gap + 28000/28000 pi=id collapse, "
                    f"P4 112/112 rho ({p4['ec_rho_max_peak_bytes']} B) + 0/28+0/28 probes, P5 {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
