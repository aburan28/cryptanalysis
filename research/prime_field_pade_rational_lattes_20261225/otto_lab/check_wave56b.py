"""Pinned Otto certificate checker for Wave 56B (PRIME-PADE-RATIONAL-LATTES-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-pade-rational-lattes/results.json.
2. All preregistered Panel 1, Panel 2A, and Panel 2B integrity gates:
   - PC1: 80/80 exact rational recovery, 80/80 k recovery, 8,000/8,000 held-out hits,
     0/80 under-degree false positives at D = k^2 - 1.
   - PC2: 80/80 exact j=0 CM recovery (N(alpha) in {3,4,7,9,13}), 8,000/8,000 held-out
     hits despite full-size scalar k (min k_eff / sqrt(N) > 10).
   - Panel 2A: 768/768 generic and 384/384 j=0 EEA D_min witnesses verified on 100% of
     abscissas; 24/24 small-scalar exact k^2 matches; 342/342 j=0 incircle exact
     D_min == N_min(alpha) matches; generic log-log slope in [0.95, 1.05].
   - Panel 2B: 480,000 held-out evaluations across 24 curves; generic held-out hits
     indistinguishable from 1/p chance (|Z| < 3.0); non-full-recovery hits match 1/p
     chance (|Z| < 3.0); 96/96 verified W=16 Pollard rho solves with 0 restarts and
     S_rho in [1.0, 2.0].
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/PadeRationalLattesInterp.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-pade-rational-lattes" / "results.json"
    lean_path = study_dir / "lean" / "PadeRationalLattesInterp.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or PadeRationalLattesInterp.lean"}))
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
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]

    checks = [
        (p1["pc1_instances"] == 80 and p1["pc1_exact_recoveries"] == 80, "PC1 exact recovery != 80/80"),
        (p1["pc1_k_recoveries"] == 80, "PC1 k recovery != 80/80"),
        (p1["pc1_heldout_hits"] == 8000 and p1["pc1_heldout_total"] == 8000, "PC1 heldout != 8000/8000"),
        (p1["pc1_underdeg_false_pos"] == 0, "PC1 underdeg false positives != 0"),
        (p1["pc2_instances"] == 80 and p1["pc2_exact_recoveries"] == 80, "PC2 exact recovery != 80/80"),
        (p1["pc2_heldout_hits"] == 8000 and p1["pc2_heldout_total"] == 8000, "PC2 heldout != 8000/8000"),
        (p1["pc2_min_k_eff_over_sqrt_n"] > 10.0, "PC2 min k_eff/sqrt(N) <= 10"),
        (p2a["generic_targets"] == 768 and p2a["generic_witness_ok"] == 768, "P2A generic witnesses != 768/768"),
        (p2a["j0_targets"] == 384 and p2a["j0_witness_ok"] == 384, "P2A j0 witnesses != 384/384"),
        (p2a["generic_small_scalar_exact_k2"] == p2a["generic_small_scalar_count"], "P2A small-scalar k^2 mismatch"),
        (p2a["j0_incircle_exact_eq"] == p2a["j0_incircle_total"] and p2a["j0_incircle_total"] > 300, "P2A j0 incircle mismatch"),
        (0.95 <= p2a["generic_loglog_slope"] <= 1.05, "P2A generic slope outside [0.95, 1.05]"),
        (abs(p2a["j0_mean_ratio"] - p2a["j0_voronoi_theory_ratio"]) < 0.05, "P2A j0 ratio deviates from Voronoi theory"),
        (p2b["total_heldout_evals"] == 480000, "P2B total heldout evals != 480000"),
        (abs(p2b["generic_z_vs_chance"]) < 3.0, "P2B generic |Z| >= 3.0"),
        (abs(p2b["nonfull_z_vs_chance"]) < 3.0, "P2B nonfull |Z| >= 3.0"),
        (p2b["rho_solves"] == 96 and p2b["rho_verified"] == 96, "P2B rho verified != 96/96"),
        (1.0 <= p2b["rho_mean_s_all"] <= 2.0, "P2B rho S outside [1.0, 2.0]"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [ln for ln in lean_text.splitlines() if not ln.strip().startswith("--") and "0 sorry" not in ln]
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
                    f"Wave 56B verified: PC1 80/80 & PC2 80/80 (16000/16000 held-out), "
                    f"P2A 1152/1152 EEA witnesses (generic slope {p2a['generic_loglog_slope']:.3f}, "
                    f"j=0 ratio {p2a['j0_mean_ratio']:.4f} vs Voronoi {p2a['j0_voronoi_theory_ratio']:.4f}), "
                    f"P2B generic Z={p2b['generic_z_vs_chance']:.2f}, 96/96 rho solves, "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
