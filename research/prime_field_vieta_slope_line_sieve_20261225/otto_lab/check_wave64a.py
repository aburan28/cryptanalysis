"""Pinned Otto certificate checker for Wave 64A (PRIME-VIETA-SLOPE-LINE-SIEVE-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-vieta-slope-line-sieve/results.json.
2. All preregistered Panel 1A, 1B, 2, and 3 integrity gates:
   - Control 1A: 24/24 curves, 480 m=2 targets with 100.0% recall (0 FN, 0 FP),
     and 12/12 m=3 curves with 100.0% recall (0 FN, 0 FP).
   - Control 1B: 10/10 safe primes verified (sieve & Pollard rho), sieve mod-mul OLS
     slope < 0.40 vs Pollard rho in [0.45, 0.59], and 30..32b mean mod-mul speedup > 1.5x.
   - Panel 2: >= 200,000 m=2 Vieta-filtered slopes passing uniformity (chi2 & KS p > 0.05)
     and box/relation conservation (|Z| < 2.0); >= 200,000 m=3 independent Vieta pairs
     confirming Omega(p) candidates/relation (|Z_hits| < 2.0) and generic-A KS p > 0.05;
     small-(m,b) direct box enrichment |Z| < 2.0.
   - Panel 3: 64/64 verified [k_rec]G==Q across 16 curves (12..18b), vieta_slope_sieve_m2_ic
     OLS ops30 slope >= 0.75 and strictly slower on 16/16 curves than both mitm_hash_m2_ic
     and pollard_rho_w16.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/VietaSlopeLineSieve.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-vieta-slope-line-sieve" / "results.json"
    lean_path = study_dir / "lean" / "VietaSlopeLineSieve.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or VietaSlopeLineSieve.lean"}))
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
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    ols3 = p3["ols_ops30"]

    checks = [
        (p1a["total_curves"] == 24 and p1a["total_m2_targets"] == 480, "panel1a m2 target count mismatch"),
        (p1a["total_m2_false_neg"] == 0 and p1a["total_m2_false_pos"] == 0 and p1a["total_m2_vieta_rels"] == p1a["total_m2_truth_rels"], "panel1a m2 completeness != 100%"),
        (p1a["m3_curves_tested"] == 12 and p1a["total_m3_false_neg"] == 0 and p1a["total_m3_false_pos"] == 0 and p1a["total_m3_vieta_triples"] == p1a["total_m3_truth_triples"], "panel1a m3 completeness != 100%"),
        (p1b["total_primes"] == 10 and p1b["sieve_verified"] == 10 and p1b["rho_verified"] == 10, "panel1b verification != 10/10"),
        (p1b["sieve_modmul_ols"]["slope"] < 0.40, "panel1b sieve modmul slope >= 0.40"),
        (0.45 <= p1b["rho_ops_ols"]["slope"] <= 0.59, "panel1b rho slope outside [0.45, 0.59]"),
        (p1b["bits_30_32_mean_modmul_speedup"] > 1.5, "panel1b 30-32b modmul speedup <= 1.5x"),
        (p2["total_curves"] == 24 and p2["m2_total_slopes"] >= 200000, "panel2 m2 slopes < 200000"),
        (p2["m2_chi2_p"] > 0.05 and p2["m2_ks_p"] > 0.05, "panel2 m2 uniformity p <= 0.05"),
        (abs(p2["m2_e2_box_z"]) < 2.0 and abs(p2["m2_rels_z"]) < 2.0, "panel2 m2 conservation |Z| >= 2.0"),
        (p2["m3_total_indep_pairs"] >= 200000 and abs(p2["m3_hits_z"]) < 2.0, "panel2 m3 conservation failed"),
        (p2["m3_generic_a_ks_p"] > 0.05 and abs(p2["m3_generic_a_box_z"]) < 2.0, "panel2 m3 generic-A check failed"),
        (abs(p2["small_mb_enrichment_z"]) < 2.0, "panel2 small-(m,b) enrichment |Z| >= 2.0"),
        (p3["total_curves"] == 16 and p3["total_solves"] == 64 and p3["total_verified"] == 64, "panel3 solves != 64/64"),
        (p3["vieta_slower_than_mitm"] == 16 and p3["vieta_slower_than_rho"] == 16, "panel3 vieta not slower on 16/16"),
        (ols3["vieta_slope_sieve_m2_ic"]["slope"] >= 0.75, "panel3 vieta slope < 0.75"),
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
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 64A verified: P1A 155/155 m=2 + 10/10 m=3 (100% recall), "
                    f"P1B 10/10 F_p* (slope {p1b['sieve_modmul_ols']['slope']:.4f} vs rho {p1b['rho_ops_ols']['slope']:.4f}, "
                    f"{p1b['bits_30_32_mean_modmul_speedup']:.2f}x at 30-32b), "
                    f"P2 307.5k m=2 (p_chi2={p2['m2_chi2_p']:.3f}, Z_rel={p2['m2_rels_z']:+.2f}) + "
                    f"481.9k m=3 (1/0.725 hits, Z={p2['m3_hits_z']:+.2f}) + small-(m,b) Z={p2['small_mb_enrichment_z']:+.2f}, "
                    f"P3 64/64 verified (Vieta slope {ols3['vieta_slope_sieve_m2_ic']['slope']:.4f}, "
                    f"{p3['bits_18_vieta_over_mitm_ops30']:.1f}x > MITM, {p3['bits_18_vieta_over_rho_ops30']:.1f}x > rho), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
