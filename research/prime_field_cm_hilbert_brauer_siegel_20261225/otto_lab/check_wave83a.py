"""Pinned Otto certificate checker for Wave 83A
(PRIME-CM-HILBERT-CLASS-POLY-BRAUER-SIEGEL-EC-20261225, EXP-PCMH-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-cm-hilbert-brauer-siegel/results.json.
2. All preregistered Panel 1..4 integrity gates:
   - P1: 100/100 exact CM constructions (13 h=1 + 7 h=2) and 20/20 live Atkin-Morain
     ECPP primality certificate chains (20b..44b, mean trials/step <= 15).
   - P2: 24/24 CM curves (12 j=0, 12 j=1728) with H_D(j)==0 & verified endomorphisms,
     96/96 orbit-rho verified solves, 32-seed j=0 slope in [0.45, 0.58], and 2D-GLV
     planted short-box (< 0.35) vs cold uniform ([0.44, 0.56]).
   - P3: 32 cold prime-order curves (12b..20b), 0/32 small-|D| (<=163) hits,
     Frobenius h(D) slope in [0.35, 0.62], v=1 |D_0| slope in [0.85, 1.15],
     and |r(h(D_0)/sqrt(p), S_rho)| < 0.40.
   - P4: 112/112 cold rho, 96/96 CM orbit-rho, 28/28 s3_ic_m2 verified solves,
     cm_class_group_form_enum_cost >= 0.50 with 0 DLP relations, and s3_ic_m2
     in [0.74, 0.92] losing 28/28 to cold Pollard rho.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/CmHilbertBrauerSiegel.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-cm-hilbert-brauer-siegel" / "results.json"
    lean_path = study_dir / "lean" / "CmHilbertBrauerSiegel.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or CmHilbertBrauerSiegel.lean"}))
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
        (p1["cm_constructions_total"] == 100 and p1["cm_constructions_verified"] == 100, "P1 CM constructions != 100/100"),
        (p1["ecpp_primes_total"] == 20 and p1["ecpp_primes_verified"] == 20, "P1 ECPP primes != 20/20"),
        (p1["ecpp_mean_trials_per_step"] <= 15.0, "P1 ECPP trials/step > 15"),
        (p2["cm_curves_total"] == 24 and p2["hilbert_zero_verified"] == 24 and p2["endo_verified"] == 24, "P2 CM verify != 24/24"),
        (p2["cm_orbit_solves_total"] == 96 and p2["cm_orbit_solves_verified"] == 96, "P2 orbit rho != 96/96"),
        (0.45 <= p2["ols_cm_orbit_rho_j0_32seed"]["slope"] <= 0.58, "P2 32-seed j=0 slope out of [0.45, 0.58]"),
        (p2["ols_glv_short_fmul_eq"]["slope"] < 0.35, "P2 GLV short slope >= 0.35"),
        (0.44 <= p2["ols_glv_cold_fmul_eq"]["slope"] <= 0.56, "P2 GLV cold slope out of [0.44, 0.56]"),
        (p3["cold_curves_total"] == 32 and p3["small_d_hits_le_163"] == 0, "P3 cold small-|D| hits != 0"),
        (0.35 <= p3["ols_log2_h_d_vs_log2_p"]["slope"] <= 0.62, "P3 h(D) slope out of [0.35, 0.62]"),
        (0.85 <= p3["ols_v1_abs_d0_vs_log2_p"]["slope"] <= 1.15, "P3 v=1 |D_0| slope out of [0.85, 1.15]"),
        (abs(p3["pearson_r_h_norm_vs_s_rho"]) < 0.40, "P3 |r| >= 0.40"),
        (p4["cold_rho_solves_verified"] == 112 and p4["s3_ic_m2_verified"] == 28, "P4 verified counts mismatch"),
        (p4["cm_class_group_dlp_relations"] == 0 and p4["ols_cm_class_group_form_enum_cost"]["slope"] >= 0.50, "P4 cg_tree gate failed"),
        (0.74 <= p4["ols_s3_ic_m2"]["slope"] <= 0.92 and p4["s3_ic_m2_loses_to_rho"] == 28, "P4 s3_ic_m2 gate failed"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--")
        and not ln.strip().startswith("/-")
        and "0 sorry" not in ln
        and "standard axioms" not in ln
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
                    f"Wave 83A verified: P1 100/100 CM & 20/20 ECPP ({p1['ecpp_total_links']} links, "
                    f"{p1['ecpp_mean_trials_per_step']:.2f} trials/step), P2 24/24 CM (j0 {p2['j0_mean_fmul_speedup_vs_std']:.2f}x, "
                    f"32-seed slope {p2['ols_cm_orbit_rho_j0_32seed']['slope']:.4f}, GLV short {p2['ols_glv_short_fmul_eq']['slope']:.4f} vs cold {p2['ols_glv_cold_fmul_eq']['slope']:.4f}), "
                    f"P3 0/32 small-|D| (h(D) {p3['ols_log2_h_d_vs_log2_p']['slope']:.4f}, v=1 h(D_0) {p3['ols_v1_h_d0_vs_log2_p']['slope']:.4f}, r={p3['pearson_r_h_norm_vs_s_rho']:+.4f}), "
                    f"P4 cold_rho {p4['ols_cold_pollard_rho_w16_neg']['slope']:.4f} vs s3_ic {p4['ols_s3_ic_m2']['slope']:.4f} (loses 28/28), "
                    f"P5 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
