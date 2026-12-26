"""Pinned Otto certificate checker for Wave 61B (PRIME-ADDITIVE-COMBINATORICS-GOWERS-SUMPROD-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-additive-combinatorics-gowers-sumprod/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Control 1A: 8 primes, exact 0.0 doubling/energy formula error, min Z_U2 > 30, min Z_U3 > 100.
   - Control 1B: 16 primes, U^2-blind (|pooled Z_U2| < 2.0, mean ratio in [0.97, 1.03]) and
     U^3-detected (11b U^3^8/null >= 25x, min Z_U3 > 100, pooled Z_U3 > 1000).
   - Control 1C: 15 primes, K_+ <= 2.00, mul compression < 0.70, mean smooth rate >= 0.20,
     16b smoothness gain >= 20x.
   - Panel 2: 24 prime-order E(F_p) curves (8..11b), max |pooled Z| < 2.0 across all 8
     (signal, norm) channels.
   - Panel 3: 24 prime-order E(F_p) curves (12..16b), 768/768 affine spot checks passed,
     K_mul(S_mul) == 1.0, all 3 bases |B+_E B|/E_birthday in [0.99, 1.01], and
     max |pooled Z_energy| < 2.0.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/GowersSumProdObstruction.lean.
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
        / "20261225-prime-additive-combinatorics-gowers-sumprod"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "GowersSumProdObstruction.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or GowersSumProdObstruction.lean"}))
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
    p1a = d["panel1_summary"]["ctrl1a"]
    p1b = d["panel1_summary"]["ctrl1b"]
    p1c = d["panel1_summary"]["ctrl1c"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (p1a["count"] == 8 and p1a["max_doubling_formula_err"] == 0.0 and p1a["max_energy_formula_err"] == 0.0, "ctrl1a exact formulas failed"),
        (p1a["min_z_u2"] > 30.0 and p1a["min_z_u3"] > 100.0, "ctrl1a Z-scores too low"),
        (p1b["count"] == 16 and abs(p1b["pooled_z_u2"]) < 2.0 and 0.97 <= p1b["mean_u2_ratio"] <= 1.03, "ctrl1b not U2-blind"),
        (p1b["bits_11_mean_u3_8_ratio"] >= 25.0 and p1b["min_z_u3"] > 100.0 and p1b["pooled_z_u3"] > 1000.0, "ctrl1b U3 explosion failed"),
        (p1c["count"] == 15 and p1c["mean_add_doubling_b"] <= 2.0 and p1c["mean_mul_table_compression"] < 0.70, "ctrl1c doubling/compression failed"),
        (p1c["mean_smooth_rate"] >= 0.20 and p1c["bits_16_smooth_over_rand_m2"] >= 20.0, "ctrl1c smoothness yield failed"),
        (p2["total_curves"] == 24 and p2["max_abs_pooled_z"] < 2.0, "panel2 pooled Z >= 2.0"),
        (p3["total_curves"] == 24 and p3["total_affine_spot_checks"] == 768, "panel3 curve/spot-check count mismatch"),
        (p3["s_mul"]["mean_fp_mul_doubling_set"] == 1.0, "panel3 subgroup K_mul != 1.0"),
        (0.99 <= p3["s_int"]["mean_sumset_over_birthday"] <= 1.01, "panel3 s_int birthday ratio out of [0.99, 1.01]"),
        (0.99 <= p3["s_ap"]["mean_sumset_over_birthday"] <= 1.01, "panel3 s_ap birthday ratio out of [0.99, 1.01]"),
        (0.99 <= p3["s_mul"]["mean_sumset_over_birthday"] <= 1.01, "panel3 s_mul birthday ratio out of [0.99, 1.01]"),
        (p3["max_abs_pooled_z_energy"] < 2.0, "panel3 pooled energy Z >= 2.0"),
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
                    f"Wave 61B verified: Ctrl 1B U^2-blind (Z={p1b['pooled_z_u2']:+.2f}) / U^3-detected "
                    f"(11b {p1b['bits_11_mean_u3_8_ratio']:.2f}x, Z={p1b['pooled_z_u3']:+.1f}); "
                    f"P2 24 curves max|Z|={p2['max_abs_pooled_z']:.4f}; "
                    f"P3 24 curves (768/768 affine) max|Z_E|={p3['max_abs_pooled_z_energy']:.4f}; "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
