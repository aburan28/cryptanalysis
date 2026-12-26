"""Pinned Otto certificate checker for Wave 60B (PRIME-GALOIS-DESCENT-KUMMER-ANNIHILATION-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-galois-descent-kummer-annihilation/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Control 1A: 16 full 2-torsion curves (14..22b), 4,800/4,800 exact homomorphisms,
     768/768 exact O(1) k mod 2 recoveries, 1,024/1,024 halving-quartic delta_2 matches.
   - Control 1B: 16 rational 3-torsion curves (p == 1 mod 3, 14..22b), 4,800/4,800 exact
     homomorphisms, 768/768 exact O(1) k mod 3 recoveries, 16/16 nontrivial in A_3 engine.
   - Panel 2A: 32 prime-order curves (12..20b), 32/32 irreducible f(x), 16,384/16,384 exact
     norm N_{L_2/F_p}(x-theta)==y^2, 16,384/16,384 chi_{L_2}(x-theta)==+1 (0.000000 bits).
   - Panel 2B: 32/32 nontrivial A_3 cubic quotients, 8,192/8,192 exact delta_{L_3}(P)==1.
   - Panel 3: 16,384 torus-character points, homomorphism failure rate in [0.80, 0.96],
     max |Z| < 2.0 across pooled Pearson/MI/FWHT, 2,048/2,048 unique halving quartic roots,
     32/32 QNR-leading quartics with #C_a(F_p)==N, m=2 relation-yield |Z| < 2.0 for B_tor
     and B_smooth, 64/64 verified solves for rho/B_tor/B_rand with rho beating B_tor on
     32/32 curves and ic_tor slope >= 0.55.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/PrimeGaloisDescentKummer.lean.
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
        / "20261225-prime-galois-descent-kummer-annihilation"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PrimeGaloisDescentKummer.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or PrimeGaloisDescentKummer.lean",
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

    checks = [
        (p1["c1a_curves"] == 16 and p1["c1a_hom_exact"] == 4800 and p1["c1a_rec_exact"] == 768,
         "Control 1A mismatch"),
        (p1["c1a_quartic_checked"] == 1024 and p1["c1a_quartic_delta2_matches"] == 1024,
         "Control 1A halving quartic mismatch"),
        (p1["c1b_curves"] == 16 and p1["c1b_hom_exact"] == 4800 and p1["c1b_rec_exact"] == 768,
         "Control 1B mismatch"),
        (p1["c1b_a3_engine_nontrivial_curves"] == 16,
         "Control 1B A3 engine cross-check != 16/16"),
        (p2["total_curves"] == 32 and p2["irreducible_cubic_curves"] == 32,
         "Panel 2 irreducible cubic count != 32"),
        (p2["p2a_total_points"] == 16384 and p2["p2a_norm_exact"] == 16384 and p2["p2a_chi_l2_one"] == 16384,
         "Panel 2A annihilation != 16384/16384"),
        (p2["p2a_max_entropy_bits"] == 0.0 and p2["p2a_max_mi_bits"] == 0.0,
         "Panel 2A nonzero entropy or MI"),
        (p2["p2b_nontrivial_a3_curves"] == 32 and p2["p2b_total_points"] == 8192 and p2["p2b_all_factors_one"] == 8192,
         "Panel 2B annihilation != 8192/8192"),
        (p3["total_curves"] == 32 and p3["total_points"] == 16384,
         "Panel 3 curve/point count mismatch"),
        (0.80 <= p3["mean_hom_fail_rate"] <= 0.96,
         "Panel 3 torus hom fail rate out of [0.80, 0.96]"),
        (p3["max_abs_corr_z"] < 2.0,
         "Panel 3 max |Z| >= 2.0"),
        (p3["total_quartic_checked"] == 2048 and p3["total_quartic_unique"] == 2048 and p3["nonsq_quartics_exact"] == 32,
         "Panel 3 quartic Lang triviality mismatch"),
        (abs(p3["rel_tor_z"]) < 2.0 and abs(p3["rel_smooth_z"]) < 2.0,
         "Panel 3 relation yield |Z| >= 2.0"),
        (p3["total_e2e_targets"] == 64 and p3["total_rho_verified"] == 64
         and p3["total_ic_tor_verified"] == 64 and p3["total_ic_rand_verified"] == 64,
         "Panel 3 E2E solve verification != 64/64"),
        (p3["rho_beats_ic_tor_curves"] == 32 and p3["max_rho_peak_bytes"] < 2048,
         "Panel 3 rho dominance or RAM check failed"),
        (p3["ic_tor_ols"]["slope"] >= 0.55 and p3["ratio_20b_ic_tor_over_rho"] > 10.0,
         "Panel 3 ic_tor scaling or 20b ratio check failed"),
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
                    f"Wave 60B verified: C1A 4800/4800 hom & 768/768 mod-2, C1B 4800/4800 hom & 768/768 mod-3, "
                    f"P2A 16384/16384 chi_L2=+1 (0.000000 b), P2B 8192/8192 delta_L3=1, "
                    f"P3 fail={p3['mean_hom_fail_rate']:.4f}, max|Z|={p3['max_abs_corr_z']:.3f}, "
                    f"rel_tor={p3['rel_tor_over_rand']:.4f}x (Z={p3['rel_tor_z']:+.3f}), "
                    f"64/64 E2E rho slope {p3['rho_ols']['slope']:.4f} beats B_tor ({p3['ic_tor_ols']['slope']:.4f}, {p3['ratio_20b_ic_tor_over_rho']:.1f}x @20b) on 32/32 curves, "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
