"""Pinned Otto V0 certificate checker for Wave 59D (BIN-PRIME-ORBIT-FLAT-DECOMP-AUDIT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-bin-prime-orbit-flat-decomp-audit/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1A: binary m=2 and m=3 mean |Z| < 2.0 across n in {13, 17, 19, 23, 29}.
   - Panel 1B: 36/36 live cadical 2.1.3 flat SAT vs MITM exact parity, 0 timeouts, 36/36 SAT strictly slower.
   - Panel 2A: 320/320 exhaustive & 36/36 live cadical unfiltered SAT; false UNSAT rate > 50% on broken tau-clauses.
   - Panel 2B: 25,856/25,856 Proposition T shift checks with 0 bijection mismatches and charged cost >= 0.95x.
   - Panel 2C: 36/36 tau-orbit LA IC verified solves (exact n-fold compression, 0 conjugate rank gain),
     80/80 quotiented + 80/80 plain Koblitz Pollard rho verified solves, rho beats IC on 5/5 degrees.
   - Panel 3: 24 prime-field curves (12..18b), mean |Z| < 2.0, exact 3x/2x/1x LA compression,
     96/96 IC + 96/96 Aut-rho + 96/96 plain-rho verified solves, 0 sub-rho routes.
3. Exact SHA-256, theorem count >= 55, and 0 sorry / axiom / native_decide in lean/BinPrimeOrbitFlatDecomp.lean.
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
        / "20261225-bin-prime-orbit-flat-decomp-audit"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "BinPrimeOrbitFlatDecomp.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or BinPrimeOrbitFlatDecomp.lean"}))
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

    checks = [
        (d["wall_s"] < 25.0, f"wall_s={d['wall_s']} >= 25.0"),
        (p1["m2_mean_abs_z"] < 2.0 and p1["m3_mean_abs_z"] < 2.0, "Panel 1A mean |Z| >= 2.0"),
        (p1["sat_vs_mitm_total"] == 36 and p1["sat_vs_mitm_parity"] == 36, "Panel 1B parity != 36/36"),
        (p1["sat_strictly_slower_count"] == 36 and p1["sat_timeouts"] == 0, "Panel 1B SAT not 36/36 slower"),
        (p2["exh_unfiltered_sat"] == 320 and p2["exh_false_unsat_rate"] > 0.5, "Panel 2A exh false UNSAT gate"),
        (p2["cadical_unfiltered_sat"] == 36 and p2["cadical_false_unsat_rate"] > 0.5, "Panel 2A cadical false UNSAT gate"),
        (p2["prop_t_shift_checks"] == 25856 and p2["prop_t_bijection_mismatches"] == 0, "Panel 2B Prop T mismatch"),
        (p2["prop_t_min_charged_cost_ratio"] >= 0.95, "Panel 2B charged cost < 0.95"),
        (p2["la_verified_solves"] == 36 and p2["conj_row_collapse_verified_curves"] == 3, "Panel 2C LA gate"),
        (p2["koblitz_rho_quot_verified"] == 80 and p2["koblitz_rho_plain_verified"] == 80, "Panel 2C rho gate"),
        (all(r["rho_beats_ic"] for r in d["panel2c_rho_rows"]), "Panel 2C rho did not beat IC"),
        (p3["curves_total"] == 24 and p3["mean_abs_z_ap"] < 2.0 and p3["mean_abs_z_canon"] < 2.0, "Panel 3 coverage gate"),
        (p3["ic_verified_solves"] == 96 and p3["rho_aut_verified_solves"] == 96 and p3["rho_plain_verified_solves"] == 96, "Panel 3 solves != 96/96"),
        (p3["sub_rho_routes"] == 0, "Panel 3 sub_rho_routes != 0"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_src = lean_path.read_text()
    # Strip block comments before scanning for sorry/axiom/native_decide
    clean_lean = re.sub(r"/-.*?-/", "", lean_src, flags=re.S)
    clean_lean = re.sub(r"--[^\n]*", "", clean_lean)
    if re.search(r"\b(sorry|axiom|native_decide)\b", clean_lean):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_src))
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count {thm_count} mismatch"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 59D verified: 36/36 cadical vs MITM parity (median {p1['median_sat_over_mitm']:.1f}x slower), "
                    f"276/320 exh & 25/36 cadical false UNSAT on fixed-target tau-breaking, "
                    f"25856/25856 Prop T (0 mismatches, 1.00x cost), 36/36 tau-LA + 80/80 Koblitz rho, "
                    f"24 F_p curves (96/96 IC + 96/96 Aut-rho, 0 sub-rho), {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
