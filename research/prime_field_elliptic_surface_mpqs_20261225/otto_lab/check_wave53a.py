"""Pinned Otto certificate checker for Wave 53A (PRIME-ELLIPTIC-SURFACE-MPQS-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-elliptic-surface-mpqs/results.json.
2. All preregistered Panel 1 & Panel 2 integrity gates:
   - 32 prime-order Mestre specializations (128/128 primary & 256/256 full sections on-curve,
     32/32 sum8 == O, 32/32 8D LLL control <= sqrt(8), 4D SVP/null in [0.90, 1.10],
     pooled |Z| < 2.5, section_comb target-shifted |Z| < 2.5).
   - 20 integer MPQS semiprimes (24..40b): 0 periodicity mismatches, all norm bounds verified,
     16/16 factored in 24..36b (20/20 all), mean enrichment 32..40b > 20x, min_div_chi2_z > 20.
   - 32 prime-order elliptic-sieve curves (12..18b): all 4 families |Z| < 2.5 on 2pt & 3pt,
     overall_max_pooled_ell_z < 3.0, 2781/2781 exact Bezout 4-point checks, and 128/128 verified
     E2E solves across all 3 methods (pollard_rho_w16, sieve_2pt_mitm, sieve_3pt_ic_style).
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/EllipticSurfaceMpqsAudit.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-elliptic-surface-mpqs" / "results.json"
    lean_path = study_dir / "lean" / "EllipticSurfaceMpqsAudit.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or EllipticSurfaceMpqsAudit.lean"}))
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
    p2a = d["panel2a_mpqs_summary"]
    p2b = d["panel2b_elliptic_summary"]

    checks = [
        (p1["total_curves"] == 32, "panel1 total_curves != 32"),
        (p1["total_primary_sections_on_curve"] == 128, "primary sections on-curve != 128"),
        (p1["total_full_sections_on_curve"] == 256, "full sections on-curve != 256"),
        (p1["sum8_inf_verified"] == 32, "sum8_inf_verified != 32"),
        (p1["ctrl8_symbolic_found"] == 32, "ctrl8_symbolic_found != 32"),
        (0.90 <= p1["svp4_geom_ratio"] <= 1.10, "svp4_geom_ratio out of [0.90, 1.10]"),
        (abs(p1["svp4_pooled_z"]) < 2.5, "svp4_pooled_z >= 2.5"),
        (abs(p1["fb_target_section_pooled_z"]) < 2.5, "fb_target_section_pooled_z >= 2.5"),
        (p1["common_short_vector_across_curves"] == 0, "common short vector across curves != 0"),
        (p2a["total_semiprimes"] == 20, "mpqs total_semiprimes != 20"),
        (p2a["total_periodicity_mismatches"] == 0, "mpqs periodicity mismatches != 0"),
        (p2a["all_norm_bounds_verified"] is True, "mpqs norm bounds failed"),
        (p2a["factored_24_36b"] == p2a["total_24_36b"], "mpqs 24..36b factoring incomplete"),
        (p2a["factored_all"] == 20, "mpqs all factoring != 20/20"),
        (p2a["mean_enrichment_32_40b"] > 20.0, "mpqs mean_enrichment_32_40b <= 20x"),
        (p2a["min_div_chi2_z"] > 20.0, "mpqs min_div_chi2_z <= 20"),
        (p2b["total_curves"] == 32, "panel2b total_curves != 32"),
        (p2b["overall_max_pooled_ell_z"] < 3.0, "panel2b pooled ell periodicity Z >= 3.0"),
        (p2b["total_cut_4pt_bezout_ok"] == p2b["total_cut_4pt_bezout_checks"], "bezout 4pt mismatch"),
        (all(abs(f["z_2pt_vs_null"]) < 2.5 and abs(f["z_3pt_vs_null"]) < 2.5 for f in p2b["families"]), "elliptic sieve family |Z| >= 2.5"),
        (p2b["e2e_rho"]["verified_solves"] == 128, "rho verified != 128"),
        (p2b["e2e_sieve2"]["verified_solves"] == 128, "sieve2 verified != 128"),
        (p2b["e2e_sieve3"]["verified_solves"] == 128, "sieve3 verified != 128"),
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
        and "0 sorry" not in ln
        and "0 axiom" not in ln
        and "0 native_decide" not in ln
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
                    f"Wave 53A verified: 32 Mestre curves (128/128 primary on-curve, 32/32 ctrl8, "
                    f"svp4/null={p1['svp4_geom_ratio']:.4f}), 20/20 MPQS factored (0/{p2a['total_periodicity_checks']} "
                    f"mismatches, {p2a['mean_enrichment_32_40b']:.1f}x enrich), 32 elliptic-sieve curves "
                    f"(max_DFT={p2b['overall_max_dft']:.3f}, 384/384 E2E solves), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
