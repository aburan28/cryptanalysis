"""Pinned Otto certificate checker for Wave 60D (PRIME-PAIRING-DISTORTION-VERHEUL-BK-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-pairing-distortion-verheul-bk/results.json.
2. All Panel 1A, 1B, 2A, 2B, and 3 integrity gates:
   - Control 1A: 16/16 supersingular k=2 non-degenerate & exact order r, 64/64 bilinear, 64/64 live MOV.
   - Control 1B: 16/16 ordinary k in {2,3,4,6} non-degenerate & exact order r, 64/64 bilinear,
     64/64 live MOV, and 64/64 (100%) F_p-rational self-pairing degeneracy e_r(P, psi(P)) == 1.
   - Panel 2A: 32/32 ordinary curves (j=0, j=1728, Velu D=-8, generic), 136/136 Frob commutativity,
     subgroup preservation, scalar action, live Tate == 1, live Weil == 1, 32/32 G2 controls nondegenerate,
     8/8 Velu psi^2 == [-2] verified.
   - Panel 2B: 2,048 random prime-order curves (12..24b), OLS log_2(k) vs log_2(N) slope in [0.95, 1.05],
     Pr[k=N-1] within 0.04 of Artin 0.3739558, 0 curves with k <= log_2^2(N) at 20..24b.
   - Panel 3: 32 curves, 32,768 points, >99.9% raw F_p-only Miller bilinearity mismatch,
     zero positive Miller-smooth relation-rate boost (rel_rate_z < 2.0), 64/64 verified W=16 Pollard rho
     and Miller-FB IC solves with 64/64 Miller-FB IC strictly slower than Pollard rho.
3. Exact SHA-256, theorem count >= 55 (96 exact), and zero sorry/axiom/native_decide in
   lean/PrimePairingDistortionVerheulBk.lean.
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
        / "20261225-prime-pairing-distortion-verheul-bk"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PrimePairingDistortionVerheulBk.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or PrimePairingDistortionVerheulBk.lean",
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
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (p1a["total_curves"] == 16 and p1a["nondegenerate_curves"] == 16, "P1A nondegenerate != 16/16"),
        (p1a["total_targets"] == 64 and p1a["bilinear_ok"] == 64 and p1a["mov_solved"] == 64, "P1A MOV != 64/64"),
        (p1b["total_curves"] == 16 and p1b["nondegenerate_curves"] == 16, "P1B nondegenerate != 16/16"),
        (p1b["total_targets"] == 64 and p1b["bilinear_ok"] == 64 and p1b["mov_solved"] == 64, "P1B MOV != 64/64"),
        (p1b["total_self_pairings"] == 64 and p1b["trivial_self_pairings"] == 64, "P1B self-pairing != 64/64"),
        (p2a["total_curves"] == 32 and p2a["g2_controls_nondegenerate"] == 32, "P2A curves/G2 != 32/32"),
        (p2a["total_endo_checks"] == 136 and p2a["frob_commutes_ok"] == 136, "P2A frob commutes != 136/136"),
        (p2a["preserves_fp_subgroup_ok"] == 136 and p2a["scalar_eigenvalue_ok"] == 136, "P2A scalar != 136/136"),
        (p2a["tate_self_one"] == 136 and p2a["weil_self_one"] == 136, "P2A Tate/Weil self != 136/136"),
        (p2a["velu_curves_verified"] == 8, "P2A Velu != 8/8"),
        (p2b["total_curves"] == 2048, "P2B total_curves != 2048"),
        (0.95 <= p2b["ols_log2k_vs_log2n"]["slope"] <= 1.05, "P2B slope outside [0.95, 1.05]"),
        (abs(p2b["frac_primitive_root"] - p2b["artin_constant"]) <= 0.04, "P2B Artin deviation > 0.04"),
        (p2b["count_k_le_log2_sq_20_24b"] == 0, "P2B small k at 20..24b != 0"),
        (p3["total_curves"] == 32 and p3["total_points_evaluated"] == 32768, "P3 curves/points mismatch"),
        (p3["overall_bilin_mismatch_rate"] > 0.999, "P3 bilinearity mismatch <= 0.999"),
        (p3["rel_rate_z"] < 2.0, "P3 positive relation-rate boost >= 2.0"),
        (p3["ic_total_targets"] == 64 and p3["rho_verified"] == 64 and p3["mil_ic_verified"] == 64, "P3 solves != 64/64"),
        (p3["mil_ic_slower_than_rho_count"] == 64, "P3 mil_ic not slower on 64/64"),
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
        and "standard axioms" not in ln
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
                    f"Wave 60D verified: P1A 64/64 & P1B 64/64 MOV (64/64 self-deg), "
                    f"P2A 32/32 curves (136/136 Tate & Weil=1, 8/8 Velu), "
                    f"P2B 2048 curves slope={p2b['ols_log2k_vs_log2n']['slope']:.4f} prim={p2b['frac_primitive_root']:.4f}, "
                    f"P3 32768 pts mis={p3['overall_bilin_mismatch_rate']:.5f} 64/64 IC/rho ({p3['mean_mil_ic_over_rho_ops30']:.2f}x), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
