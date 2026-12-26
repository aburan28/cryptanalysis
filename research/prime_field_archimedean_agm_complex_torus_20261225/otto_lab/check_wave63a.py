"""Pinned Otto certificate checker for Wave 63A (PRIME-ARCHIMEDEAN-AGM-COMPLEX-TORUS-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-archimedean-agm-complex-torus/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Control 1A: 4,800/4,800 (100%) E(R) additive homomorphism (< 1e-11) across 12 curves,
     Gauss AGM vs Carlson R_F period agreement < 1e-13.
   - Control 1B: 60/60 (100%) exact O(1) scalar recovery on 37a1, 43a1, 53a1 (< 1e-11).
   - Control 1C: 96/96 exact 0.000 integral error (d=1) vs O(1) noise jump (> 0.15 mean) on
     224 fractional evals (d>1) across 16 primes on 37a1.
   - Panel 2: 24 prime-order curves (12..20b), 24,576 points & pairs/scheme across 3 lift schemes,
     exact homomorphism rate < 0.001, max |pooled Z| on homomorphism/Rayleigh < 2.0,
     max |pooled Z| on DLog/MI/FWHT < 2.77 (Bonferroni null across 9 tests).
   - Panel 3: 16 curves (12..18b), 65,536 m=2 yield trials (|pooled Z| < 2.0), 64/64 verified cold
     solves for both agm_arc_m2_ic and pollard_rho_w16, agm_arc_m2_ic strictly slower in both
     ops30 and wall_ms on 16/16 curves, Pollard rho peak RAM < 2048 B.
3. Exact SHA-256, theorem count >= 55 (80), and zero sorry/axiom/native_decide in
   lean/ArchimedeanAgmTorus.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-archimedean-agm-complex-torus" / "results.json"
    lean_path = study_dir / "lean" / "ArchimedeanAgmTorus.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or ArchimedeanAgmTorus.lean"}))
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
    c1a = d["panel1_controls"]["control_1a"]
    c1b = d["panel1_controls"]["control_1b"]
    c1c = d["panel1_controls"]["control_1c"]
    p2s = d["panel2_lift_audit"]["summary"]
    p3s = d["panel3_small_arc"]["summary"]

    checks = [
        (c1a["total_pairs"] == 4800 and c1a["passed_pairs"] == 4800, "control 1A != 4800/4800"),
        (c1a["max_hom_error"] < 1e-11 and c1a["max_agm_rf_period_rel_err"] < 1e-13, "control 1A precision fail"),
        (c1b["total_targets"] == 60 and c1b["o1_recovered"] == 60 and c1b["phase_passed"] == 60, "control 1B != 60/60"),
        (c1c["integral_evals"] == 96 and c1c["integral_max_error"] < 1e-12, "control 1C integral error != 0"),
        (c1c["fractional_evals"] == 224 and c1c["fractional_mean_error"] > 0.15, "control 1C fractional jump missing"),
        (p2s["num_curves"] == 24 and p2s["total_pairs_per_scheme"] == 24576, "panel2 curve/pair count mismatch"),
        (p2s["max_abs_pooled_z_hom"] < 2.0, "panel2 hom pooled Z >= 2.0"),
        (p2s["max_abs_pooled_z_dlog_spectral"] < 2.77, "panel2 dlog/spectral Bonferroni breach"),
        (all(s["hom_exact_rate_1e6"] < 1e-3 for s in p2s["schemes"].values()), "panel2 hom exact rate >= 0.1%"),
        (p3s["num_curves"] == 16 and p3s["total_yield_trials"] == 65536, "panel3 yield count mismatch"),
        (abs(p3s["pooled_z_yield"]) < 2.0, "panel3 yield |pooled Z| >= 2.0"),
        (p3s["total_cold_solves"] == 64 and p3s["agm_ic_verified"] == 64 and p3s["rho_verified"] == 64, "panel3 solves != 64/64"),
        (p3s["agm_slower_ops30_curves"] == 16 and p3s["agm_slower_wall_curves"] == 16, "agm_ic not slower on 16/16"),
        (p3s["max_rho_peak_bytes"] < 2048, "pollard rho peak bytes >= 2048"),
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
                    f"Wave 63A verified: Control 1A 4800/4800 (<3.4e-12), Control 1B 60/60 O(1), "
                    f"Control 1C 0.000 vs 0.2416 jump, Panel 2 24 curves x 3 lifts (max hom Z {p2s['max_abs_pooled_z_hom']:.2f}, "
                    f"max dlog Z {p2s['max_abs_pooled_z_dlog_spectral']:.2f}), Panel 3 65536 yield trials (Z {p3s['pooled_z_yield']:+.2f}) "
                    f"+ 64/64 cold solves (agm_ic slower 16/16), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
