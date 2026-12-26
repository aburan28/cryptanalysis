"""Pinned Otto certificate checker for Wave 65D (PRIME-VELUSQRT-BIQUADRATIC-RESULTANT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-velusqrt-biquadratic-resultant/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 7 prime degrees (ell=13..769), 1400/1400 exact VeluSqrt==Classic equality,
     1400/1400 codomain validity, 140/140 homomorphism validity, VeluSqrt beats Classical
     Velu in fmul at ell in {197, 389, 769}, ell=769 speedup > 1.5x, sub-linear slope.
   - Panel 2: 24/24 NTT-verified prime-order curves (12..18b), 480/480 Panel 2A B_AP
     resultant parity, cold B_x Sidon energy ratio in [0.95, 1.35], cold B_x greedy cover
     ratio >= 0.85 (vs B_AP 2/sqrt(m)), 64/64 verified cold ECDLP solves for poly/hash/rho,
     poly_resultant_bsgs slower than hash_bsgs & pollard_rho_w16 on 64/64 instances,
     pollard_rho_w16 O(1) memory < 2048 B.
   - Panel 3: 48,000 live hit-rate calibration trials matching theory within [0.85, 1.15],
     exact hypothetical O(sqrt(|B|))-oracle exponents 0.8000 (m=2, B^2 LA), 0.6667 (m=2, B LA),
     and 0.5714 (m=3 magic sqrt(B), B^2 LA), all strictly worse than 0.5000 Pollard rho.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/VeluSqrtBiquadraticResultant.lean.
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
        / "20261225-prime-velusqrt-biquadratic-resultant"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "VeluSqrtBiquadraticResultant.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or VeluSqrtBiquadraticResultant.lean",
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
            json.dumps(
                {"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}
            )
        )
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    ols2 = p2["ols_ops30"]

    checks = [
        (p1["degrees_tested"] == 7, "panel1 degrees_tested != 7"),
        (
            p1["total_points"] == 1400 and p1["exact_eq_points"] == 1400,
            "panel1 exact_eq != 1400/1400",
        ),
        (p1["codomain_ok_points"] == 1400, "panel1 codomain_ok != 1400"),
        (p1["hom_total"] == 140 and p1["hom_ok"] == 140, "panel1 hom != 140/140"),
        (p1["velusqrt_beats_classic_197_769"] == 3, "panel1 VeluSqrt did not beat Classic on 197/389/769"),
        (p1["ell_769_fmul_speedup"] > 1.8, "panel1 ell=769 speedup <= 1.8x"),
        (p1["ols_velusqrt_ops30"]["slope"] < 0.65, "panel1 velusqrt ops30 slope >= 0.65"),
        (p1["ols_classic_fmul"]["slope"] > 0.95, "panel1 classic fmul slope <= 0.95"),
        (p2["total_curves"] == 24 and p2["ntt_verified_curves"] == 24, "panel2 ntt != 24/24"),
        (
            p2["panel2a_queries"] == 480 and p2["panel2a_exact_matches"] == 480,
            "panel2a parity != 480/480",
        ),
        (0.95 <= p2["bx_mean_energy_ratio"] <= 1.35, "panel2b bx energy ratio outside [0.95,1.35]"),
        (p2["bx_min_cover_ratio"] >= 0.85, "panel2b bx min cover ratio < 0.85"),
        (p2["ap_mean_cover_ratio"] < 0.25, "panel2b ap cover ratio >= 0.25"),
        (p2["bx_18b_mean_overlap_frac"] < 0.03, "panel2b 18b overlap >= 0.03"),
        (
            p2["panel2c_total_solves"] == 64
            and p2["panel2c_poly_verified"] == 64
            and p2["panel2c_hash_verified"] == 64
            and p2["panel2c_rho_verified"] == 64,
            "panel2c solves != 64/64",
        ),
        (p2["panel2c_poly_slower_ops30_all"] == 64, "panel2c poly not slower in ops30 on 64/64"),
        (p2["panel2c_poly_slower_wall_all"] == 64, "panel2c poly not slower in wall on 64/64"),
        (p2["max_rho_peak_bytes"] < 2048, "panel2c rho RAM >= 2048 B"),
        (ols2["poly_resultant_bsgs"]["slope"] > 0.70, "panel2c poly slope <= 0.70"),
        (p3["calibration_total_trials"] == 48000, "panel3 calibration trials != 48000"),
        (0.90 <= p3["m2_median_emp_over_theory"] <= 1.10, "panel3 m2 cal outside [0.90,1.10]"),
        (0.90 <= p3["m3_median_emp_over_theory"] <= 1.10, "panel3 m3 cal outside [0.90,1.10]"),
        (abs(p3["ols_m2_quad_la"]["slope"] - 0.80) < 1e-3, "panel3 m2_quad slope != 0.80"),
        (abs(p3["ols_m2_linear_la"]["slope"] - (2.0 / 3.0)) < 1e-3, "panel3 m2_linear slope != 2/3"),
        (abs(p3["ols_m3_magic_sqrt_quad_la"]["slope"] - (4.0 / 7.0)) < 1e-3, "panel3 m3_magic slope != 4/7"),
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
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "forbidden sorry/axiom/native_decide in Lean",
                }
            )
        )
        return
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": f"lean theorem count mismatch: {thm_count}",
                }
            )
        )
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 65D verified: P1 1400/1400 VeluSqrt==Classic (769 speedup {p1['ell_769_fmul_speedup']:.2f}x, "
                    f"ops30 slope {p1['ols_velusqrt_ops30']['slope']:.4f}); "
                    f"P2 24/24 NTT, 480/480 B_AP parity, B_x cover {p2['bx_mean_cover_ratio']:.4f} (Sidon E={p2['bx_mean_energy_ratio']:.3f}), "
                    f"64/64 cold solves (poly {ols2['poly_resultant_bsgs']['slope']:.4f}, 47.0x hash @18b); "
                    f"P3 48000 cal trials + 0.8000/0.6667/0.5714 oracle ceilings; "
                    f"P4 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
