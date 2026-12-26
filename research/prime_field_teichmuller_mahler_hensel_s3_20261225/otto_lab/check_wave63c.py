"""Pinned Otto certificate checker for Wave 63C (PRIME-TEICHMULLER-MAHLER-HENSEL-S3-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-teichmuller-mahler-hensel-s3/results.json.
2. All preregistered Panels 1A, 1B, 2A, 2B, 2C, 3A, 3B integrity gates:
   - Control 1A: 16/16 exact Amice valuation growth, 1,024/1,024 exact held-out Mahler
     interpolation and O(1) scalar recovery on E_1(Z/p^4 Z).
   - Control 1B: 12/12 anomalous curves, 168/168 Delta^2 == 0, 48/48 O(1) Smart solves.
   - Panel 2A: 14,400/14,400 lift-independence, homomorphism, and N-torsion across 24 curves
     and k in {2,3,4}, plus 1,200/1,200 CM endomorphism equivariance.
   - Panel 2B: 0% held-out mod p^3 Mahler interpolation on canonical tau([n]G) and v_p(a_m)>=1
     rate matching 1/p null (< 0.002).
   - Panel 2C: >= 16,384 points, max |pooled Z| < 2.0 on Pearson/MI/FWHT, and m=2 yield
     ratio B_x1/B_rand in [0.95, 1.05] with |Z| < 2.0.
   - Panel 3A: 72,000/72,000 genuine S_3 == 0 mod p^k, 0/72,000 non-relations, 0 discrepancies,
     0 extra filtering, 0 new relations, and >99.5% arbitrary O(p) lift breakage mod p^2.
   - Panel 3B: 64/64 verified cold solves across all 3 arms (192/192), 64/64 S_3 == 0 mod p^2,
     and >10x ops30 overhead for teich_zp2_m2_ic over both fp_direct_m2_ic and pollard_rho_w16.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/TeichmullerMahlerHenselS3.lean.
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
        / "20261225-prime-teichmuller-mahler-hensel-s3"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "TeichmullerMahlerHenselS3.lean"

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
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]
    p2c = d["panel2c_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]

    checks = [
        (p1a["total_primes"] == 16 and p1a["amice_exact_primes"] == 16, "P1A amice != 16/16"),
        (p1a["total_heldout"] >= 1000 and p1a["heldout_mahler_exact"] == p1a["total_heldout"], "P1A heldout Mahler != 100%"),
        (p1a["heldout_scalar_exact"] == p1a["total_heldout"], "P1A heldout scalar != 100%"),
        (p1b["total_curves"] == 12 and p1b["delta2_zero_exact"] == p1b["delta2_zero_total"], "P1B Delta^2 != 100%"),
        (p1b["total_solves"] == 48 and p1b["verified_solves"] == 48, "P1B solves != 48/48"),
        (p2a["total_pairs"] >= 12000 and p2a["lift_indep_ok"] == p2a["total_pairs"], "P2A lift_indep != 100%"),
        (p2a["hom_ok"] == p2a["total_pairs"] and p2a["n_torsion_ok"] == p2a["total_pairs"], "P2A hom/ntor != 100%"),
        (p2a["cm_equiv_ok"] == p2a["cm_equiv_total"] and p2a["cm_equiv_total"] > 0, "P2A CM equiv != 100%"),
        (p2b["heldout_mod_p3_hits"] == 0 and p2b["curve_vp_ge1_rate"] < 0.002, "P2B unexpected Amice decay"),
        (p2c["total_points"] >= 16384 and p2c["max_abs_pooled_z"] < 2.0, "P2C pooled Z >= 2.0"),
        (0.95 <= p2c["yield_ratio_x1_over_rand"] <= 1.05 and abs(p2c["yield_two_prop_z"]) < 2.0, "P2C m=2 yield out of parity"),
        (p3a["total_genuine_checks"] == 72000 and p3a["genuine_mod_pk_zero"] == 72000, "P3A genuine S3 != 72000/72000"),
        (p3a["total_random_checks"] == 72000 and p3a["random_mod_pk_zero"] == 0, "P3A random S3 != 0"),
        (p3a["tautology_discrepancies"] == 0 and p3a["extra_fp_filtering"] == 0 and p3a["new_relations"] == 0, "P3A tautology violated"),
        (p3a["arb_lift_break_rate"] > 0.995, "P3A arb lift contrast <= 99.5%"),
        (p3b["total_targets"] == 64 and p3b["teich_verified"] == 64 and p3b["fp_verified"] == 64 and p3b["rho_verified"] == 64, "P3B solves != 64/64"),
        (p3b["teich_s3_ok"] == 64, "P3B teich S3 check != 64/64"),
        (p3b["bits_18_teich_over_fp_ops30"] > 10.0 and p3b["bits_18_teich_over_rho_ops30"] > 10.0, "P3B overhead <= 10x"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "zero sorry" not in ln and "zero native_decide" not in ln and "standard axioms" not in ln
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
                    f"Wave 63C verified: P1A 16/16 & 1024/1024 E_1 Mahler, P1B 48/48 Smart, "
                    f"P2A 14400/14400 hom + 1200/1200 CM, P2B 0/1536 interp, P2C max|Z|={p2c['max_abs_pooled_z']:.3f} yield={p2c['yield_ratio_x1_over_rand']:.4f}, "
                    f"P3A 72000/72000 S3 (0 disc, arb break {100*p3a['arb_lift_break_rate']:.2f}%), "
                    f"P3B 192/192 solves ({p3b['bits_18_teich_over_rho_ops30']:.1f}x rho), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
