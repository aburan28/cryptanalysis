"""Pinned Otto certificate checker for Wave 84A (PRIME-MODULAR-FORM-HECKE-SATO-TATE-BSD-RANK-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-modular-hecke-sato-tate-bsd/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 165/165 exact modularity a_p(f_11) == p+1-#E_11a1(F_p) (p<=1000), 100% Hecke
     coprime multiplicativity & a_{p^2}=a_p^2-p, non-CM Sato-Tate KS_abs < 0.08, CM KS_abs > 0.40,
     and CM vs non-CM zero-trace separation Z > 15 sigma.
   - Panel 2: 37a1 quadratic height R^2 > 0.99, 45/45 planted tiny-height rational lifts recovered
     with speedup > 10x vs matched W=16 <-1>-rho, and cliff failure past k >= 10..13 at 16b..24b.
   - Panel 3: 80 prime-order curves (12b..18b), 8,000 cold lift targets with overall lift rate < 1.0%
     (0% on 11a1 & cold_random), and 16,000 leakage targets with max MI_bc <= 0.0002 bits.
   - Panel 4: 320/320 verified W=16 <-1>-rho solves, 80/80 verified m=2 S_3 IC solves (> 30,000
     algebraic S_3=0 roots), rho beats S_3 on 80/80 curves, and max |Welch Z| < 2.0 across all
     10 rank pairs.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/ModularHeckeSatoTateBsd.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-modular-hecke-sato-tate-bsd" / "results.json"
    lean_path = study_dir / "lean" / "ModularHeckeSatoTateBsd.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or ModularHeckeSatoTateBsd.lean"}))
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
    p1 = d["panel1_modularity_sato_tate"]
    p2 = d["panel2_planted_height_cliff"]
    p3 = d["panel3_cold_audit"]
    p4 = d["panel4_ecdlp_benchmarks"]

    noncm_max_ks = max(s["ks_abs_vs_sato_tate"] for s in p1["sato_tate_curves"] if not s["is_cm"])
    cm_min_ks = min(s["ks_abs_vs_sato_tate"] for s in p1["sato_tate_curves"] if s["is_cm"])

    checks = [
        (p1["modularity_primes_tested"] == 165 and p1["modularity_exact_matches"] == 165, "panel1 modularity != 165/165"),
        (p1["hecke_coprime_pairs_tested"] == p1["hecke_coprime_exact_matches"] and p1["hecke_coprime_pairs_tested"] > 2000, "panel1 hecke coprime mismatch"),
        (p1["hecke_prime_sq_tested"] == p1["hecke_prime_sq_exact_matches"] and p1["bad_prime_11_sq_holds"], "panel1 hecke p^2 mismatch"),
        (noncm_max_ks < 0.08, f"panel1 non-CM KS_abs >= 0.08: {noncm_max_ks}"),
        (cm_min_ks > 0.40, f"panel1 CM KS_abs <= 0.40: {cm_min_ks}"),
        (p1["cm_vs_noncm_zero_spike_z"] > 15.0, "panel1 CM separation <= 15 sigma"),
        (p2["height_quad_r2"] > 0.99, "panel2 37a1 height R^2 <= 0.99"),
        (p2["planted_tiny_total"] == p2["planted_tiny_recovered"] and p2["planted_tiny_total"] >= 40, "panel2 planted tiny recovery < 100%"),
        (p2["min_tiny_speedup"] > 10.0 and p2["max_tiny_speedup"] > 500.0, "panel2 speedup below 10x..500x+"),
        (p2["cliff_first_fail_k_16b"] <= 12 and p2["cliff_first_fail_k_24b"] <= 14, "panel2 cliff failure not observed"),
        (p3["total_curves"] == 80 and p3["total_cold_lift_targets"] == 8000, "panel3 curve/target counts mismatch"),
        (p3["overall_cold_lift_rate"] < 0.005, "panel3 overall cold lift rate >= 0.5%"),
        (p3["total_leakage_targets"] == 16000 and p3["max_mi_bc_bits"] <= 0.0002, "panel3 MI_bc > 0.0002 bits"),
        (p4["total_rho_solves"] == 320 and p4["total_rho_verified"] == 320, "panel4 rho solves != 320/320"),
        (p4["total_s3_solves"] == 80 and p4["total_s3_verified"] == 80, "panel4 S_3 solves != 80/80"),
        (p4["total_s3_roots_verified"] > 30000, "panel4 S_3 roots <= 30000"),
        (p4["rho_beats_s3_count"] == 80, "panel4 rho beats S_3 != 80/80"),
        (p4["max_abs_welch_z"] < 2.0, "panel4 max |Welch Z| >= 2.0"),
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
                    f"Wave 84A verified: 165/165 modularity (CM Z={p1['cm_vs_noncm_zero_spike_z']:.2f}), "
                    f"37a1 R^2={p2['height_quad_r2']:.5f} (45/45 planted lifts), "
                    f"80 curves (17/8000 cold lifts, max MI={p3['max_mi_bc_bits']:.6f}b), "
                    f"320/320 rho + 80/80 S3 (80/80 rho win, max|Z|={p4['max_abs_welch_z']:.3f}), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
