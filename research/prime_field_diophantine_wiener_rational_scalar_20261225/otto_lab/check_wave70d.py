"""Pinned Otto certificate checker for Wave 70D (PRIME-DIOPHANTINE-WIENER-RATIONAL-SCALAR-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-diophantine-wiener-rational-scalar/results.json.
2. All preregistered Panel 1A, 1B, 2A, 2B, and 3 integrity gates:
   - Panel 1A: 120/120 exact Wiener/Legendre CF recoveries (20..48b), max hitting step < 40.
   - Panel 1B: 72/72 verified rational MITM and 72/72 verified W=16 Pollard rho solves (16..32b),
     rational MITM OLS gops slope in [0.22, 0.28], 28..32b speedup > 30x.
   - Panel 2A: 24,000/24,000 cold scalars obey Dirichlet bound M(k) <= floor(sqrt(N)),
     all 6 CDF points strictly obey counting ceiling (2*B + 1)^2 / N, median in [0.55, 0.68],
     0/10,000 strict Wiener-zone hits at 24..28b.
   - Panel 2B: 12,000 cold targets across x(Q)/p, y(Q)/p, and (y/x)/p yield max |Z| < 2.0.
   - Panel 3: 216/216 verified cold solves (14..22b), rational_bsgs_cold gops slope in [0.46, 0.54],
     RAM slope in [0.48, 0.52], 22b RAM ratio over O(1)-RAM Pollard rho > 50x, Wiener ablation fail > 90%.
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/DiophantineWienerRationalScalar.lean.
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
        / "20261225-prime-diophantine-wiener-rational-scalar"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "DiophantineWienerRationalScalar.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or DiophantineWienerRationalScalar.lean",
                }
            )
        )
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        print(
            json.dumps(
                {"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}
            )
        )
        return
    if art.get("lean_sha256") != lean_sha:
        print(
            json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"})
        )
        return

    d = json.loads(res_path.read_text())
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (d["wall_s"] < 20.0, "wall_s >= 20.0"),
        (p1a["total_instances"] == 120 and p1a["recovered_total"] == 120, "P1A != 120/120"),
        (p1a["legendre_recovered"] == 60 and p1a["rsa_wiener_recovered"] == 60, "P1A split != 60/60"),
        (p1a["max_hit_step"] < 40 and p1a["max_hit_step_48b"] < 40, "P1A max_hit_step >= 40"),
        (p1b["total_targets"] == 72 and p1b["mitm_verified"] == 72 and p1b["rho_verified"] == 72, "P1B != 72/72"),
        (0.22 <= p1b["mitm_gops_ols_slope"] <= 0.28, "P1B mitm slope outside [0.22, 0.28]"),
        (p1b["mean_speedup_28b"] > 30.0 and p1b["mean_speedup_32b"] > 30.0, "P1B speedup <= 30x"),
        (p2a["total_curves"] == 24 and p2a["total_cold_scalars"] == 24000, "P2A corpus != 24/24000"),
        (p2a["dirichlet_bound_ok"] == 24000, "P2A dirichlet_bound_ok != 24000"),
        (p2a["all_cdf_obey_counting_ceiling"] is True, "P2A CDF violated counting ceiling"),
        (0.55 <= p2a["median_m_over_sqrt_n"] <= 0.68, "P2A median outside [0.55, 0.68]"),
        (p2a["wiener_strict_hits_24_28b"] == 0, "P2A strict Wiener hits 24..28b != 0"),
        (p2b["total_cold_targets"] == 12000, "P2B total_cold_targets != 12000"),
        (p2b["max_abs_z"] < 2.0, "P2B max_abs_z >= 2.0"),
        (p3["total_verified_solves"] == 216, "P3 total_verified_solves != 216"),
        (p3["rational_bsgs_verified"] == 72 and p3["classic_bsgs_verified"] == 72 and p3["pollard_rho_verified"] == 72, "P3 solver counts != 72"),
        (0.46 <= p3["rational_gops_ols_slope"] <= 0.54, "P3 rat gops slope outside [0.46, 0.54]"),
        (0.48 <= p3["rational_ram_ols_slope"] <= 0.52, "P3 rat RAM slope outside [0.48, 0.52]"),
        (p3["ram_bytes_ratio_22b_rat_over_rho"] > 50.0, "P3 22b RAM bytes ratio <= 50x"),
        (p3["wiener_ablation_fail_rate"] > 0.90, "P3 Wiener ablation fail rate <= 90%"),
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
        and not ln.strip().startswith("/-")
        and "0 sorry" not in ln
        and "zero `sorry`" not in ln
        and "custom axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(
            json.dumps(
                {"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}
            )
        )
        return
    if thm_count < 65 or art.get("lean_theorem_count") != thm_count:
        print(
            json.dumps(
                {"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}
            )
        )
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 70D verified: P1A 120/120 CF (max step {p1a['max_hit_step']}), "
                    f"P1B 72/72 O(N^1/4) (slope {p1b['mitm_gops_ols_slope']:.4f}, {p1b['mean_speedup_32b']:.1f}x at 32b), "
                    f"P2A 24000/24000 Dirichlet (med {p2a['median_m_over_sqrt_n']:.4f}, 0/10k strict 24..28b), "
                    f"P2B 12000 targets max|Z|={p2b['max_abs_z']:.3f}, "
                    f"P3 216/216 cold (rat slope {p3['rational_gops_ols_slope']:.4f}, {p3['ram_bytes_ratio_22b_rat_over_rho']:.1f}x RAM vs rho), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
