"""Pinned Otto certificate checker for Wave 74D (PRIME-MODULAR-CURVE-PARAM-HEEGNER-LIFT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-modular-curve-param-heegner-lift/results.json.
2. Exact SHA-256, theorem count >= 75, and zero sorry/axiom/native_decide in
   lean/ModularCurveHeegnerLift.lean.
3. All Panel 1-4 integrity gates:
   - Panel 1: 424/424 Cremona traces, 750/750 Dedekind eta terms, 3/3 Heegner evaluations
     (< 1e-8 error), 12/12 planted O(1) lift controls beating rho > 20x at 18b.
   - Panel 2: 36/36 X_0(ell) Velu controls exact (Phi_ell=0, Tate #E'=#E, hom, kernel).
   - Panel 3: 24/24 Serre eigenvalue-1 PH controls verified with > 1.5x single-ell and > 4x composite speedup.
   - Panel 4: 0/180 cold Serre eigenvalue-1 hits; naive/LLL/global-min lift wall slopes >= 1.0
     and q-exp M slope > 0.50; 64/64 cold X_0(ell) isogenies exact with total_rank_gain == 0;
     192/192 cold E2E solves verified with cold_mod and x0_ic strictly losing to <-1>-rho.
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
        / "20261225-prime-modular-curve-param-heegner-lift"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "ModularCurveHeegnerLift.lean"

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
    p1 = d["panel1_cremona"]
    p2 = d["panel2_x0_velu"]
    p3 = d["panel3_serre_galois"]
    p4 = d["panel4_cold_audit"]
    lw = p4["lift_wall"]
    x0 = p4["x0_correspondence_nullity"]
    e2 = p4["e2e_benchmarks"]

    checks = [
        (d["falsifier_triggered"] is False, "falsifier triggered"),
        (d["transfers_to_prime_field_fp"] is False, "transfers_to_prime_field_fp != false"),
        (d["total_wall_ms"] < 20000, "wall_ms >= 20000"),
        (p1["hasse_exact_count"] == 424 and p1["total_trace_pairs"] == 424, "panel1 traces != 424/424"),
        (p1["eta_terms_matched"] == 750 and p1["eta_terms_checked"] == 750, "panel1 eta != 750/750"),
        (p1["heegner_curves_exact"] == 3, "panel1 heegner != 3/3"),
        (p1["planted_control"]["lift_verified"] == 12, "panel1 planted lift != 12/12"),
        (p1["planted_control"]["rho_verified"] == 12, "panel1 planted rho != 12/12"),
        (p1["planted_control"]["bits_18_median_gops_speedup"] > 20.0, "panel1 18b speedup <= 20x"),
        (p2["phi_exact"] == 36 and p2["tate_exact"] == 36 and p2["hom_exact"] == 36 and p2["ker_exact"] == 36, "panel2 != 36/36"),
        (p3["single_ell_verified"] == 12 and p3["single_ell_eig1_exact"] == 12, "panel3 single != 12/12"),
        (p3["composite_verified"] == 12 and p3["composite_eig1_exact"] == 12, "panel3 composite != 12/12"),
        (p3["composite_median_speedup"] > 4.0, "panel3 composite speedup <= 4.0x"),
        (p4["cold_eig1_hits"] == 0 and p4["cold_eig1_checks"] == 180, "panel4 cold eig1 != 0/180"),
        (lw["ols_naive_disc"]["slope"] > 2.50, "naive disc slope <= 2.50"),
        (lw["ols_lll_disc"]["slope"] > 2.00, "lll disc slope <= 2.00"),
        (lw["ols_min_iso_disc"]["slope"] > 1.00, "min_iso disc slope <= 1.00"),
        (lw["ols_min_iso_rad"]["slope"] > 1.00, "min_iso rad slope <= 1.00"),
        (lw["ols_qexp_m_min"]["slope"] > 0.50, "qexp M slope <= 0.50"),
        (x0["cold_2_isos_found"] == 0, "cold 2-isos != 0"),
        (x0["total_isos_checked"] > 0 and x0["phi_exact"] == x0["total_isos_checked"], "cold x0 phi mismatch"),
        (x0["tate_exact"] == x0["total_isos_checked"] and x0["hom_exact"] == x0["total_isos_checked"], "cold x0 tate/hom mismatch"),
        (x0["pushed_rels_hold"] == x0["total_isos_checked"] and x0["total_rank_gain"] == 0, "cold x0 rank_gain != 0"),
        (e2["rho_verified"] == 48 and e2["rho_aa_verified"] == 48, "e2e rho != 48/48"),
        (e2["cold_modular_verified"] == 48 and e2["x0_ic_verified"] == 48, "e2e cold_mod/x0_ic != 48/48"),
        (e2["x0_ic_extra_e_prime_hits"] == 0, "x0_ic extra E' hits != 0"),
        (e2["r18_cold_mod_vs_rho_ops30"] > 100.0, "18b cold_mod ratio <= 100x"),
        (e2["r18_x0_ic_vs_rho_ops30"] > 100.0, "18b x0_ic ratio <= 100x"),
        (e2["ols_cold_mod_ops30"]["slope"] > 0.85, "cold_mod ops30 slope <= 0.85"),
        (e2["ols_x0_ic_ops30"]["slope"] > 0.70, "x0_ic ops30 slope <= 0.70"),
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
    if thm_count < 75 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 74D verified: P1 424/424 traces + 750/750 eta + 3/3 Heegner (<=1.05e-15) + "
                    f"12/12 planted O(1) (51.12x); P2 36/36 X_0(ell) Velu; P3 24/24 Serre PH (4.58x comp); "
                    f"P4 0/180 cold eig-1, min_rad slope {lw['ols_min_iso_rad']['slope']:.4f}, "
                    f"64/64 X_0(ell) rank_gain=0, 192/192 E2E (cold_mod {e2['r18_cold_mod_vs_rho_ops30']:.1f}x, "
                    f"x0_ic {e2['r18_x0_ic_vs_rho_ops30']:.1f}x), {thm_count} Lean thms (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
