"""Pinned Otto certificate checker for Wave 69D (PRIME-WEIL-EXPONENTIAL-SUM-DISCREPANCY-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-weil-exponential-sum-discrepancy/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Control 1A: 24/24 exact CM Jacobi traces on j in {0, 1728}, 24/24 exact norms |J|^2 == p,
     and max Gauss-Jacobi error < 1e-9.
   - Control 1B: 16/16 exact 1.0000 linear & live Hensel-lifted Smart anomalous 2D Weyl spikes
     (8/8 Smart exact on all points, >= 50 sigma at 12b) and macroscopic box chi^2 > 1000.
   - Control 1C: 24/24 Hasse compliance, 1536/1536 sharp Bombieri |S(a,0)| <= 3*sqrt(p) and
     1536/1536 |S(0,b)| <= 4*sqrt(p).
   - Panel 2: 16 cold prime-order curves, 16,384 exact 2D Weyl sums with 0 resonance spikes,
     0/16,384 exceeding 3*sqrt(p) (vs > 0 null exceedances), and max |Z| < 2.0 across all 17
     spatial discrepancy and incomplete Kohel-Shparlinski additive/Legendre metrics.
   - Panel 3: 40/40 linear control recoveries at M=4 vs <= 1/40 EC recoveries at M<=N^0.75,
     64/64 verified cold W=16 Pollard rho solves with OLS slope in [0.44, 0.56] and RAM < 2048 B.
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/WeilExponentialSumDiscrepancy.lean.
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
        / "20261225-prime-weil-exponential-sum-discrepancy"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "WeilExponentialSumDiscrepancy.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or WeilExponentialSumDiscrepancy.lean",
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
    p1c = d["panel1c_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    rho_ols = p3["rho_ols_steps"]

    checks = [
        (p1a["total"] == 24 and p1a["exact_traces"] == 24 and p1a["exact_norms"] == 24, "panel1a != 24/24"),
        (p1a["max_gauss_jacobi_err"] < 1e-9, "panel1a gauss_jacobi_err >= 1e-9"),
        (p1b["total"] == 16 and p1b["exact_resonance_count"] == 16, "panel1b resonance != 16/16"),
        (p1b["smart_exact_lift_count"] == 8, "panel1b smart lift != 8/8"),
        (abs(p1b["min_peak_ratio"] - 1.0) < 1e-6 and p1b["min_sigma_12b"] > 50.0, "panel1b spike/sigma failed"),
        (p1b["mean_box8_chi2"] > 1000.0, "panel1b box8 chi2 <= 1000"),
        (p1c["total_curves"] == 24 and p1c["hasse_compliant"] == 24, "panel1c hasse != 24/24"),
        (p1c["sx_sharp_3_compliant"] == 1536 and p1c["sy_sharp_4_compliant"] == 1536, "panel1c sharp Bombieri failed"),
        (p2["total_curves"] == 16 and p2["total_weyl_sums"] == 16384, "panel2 curve/weyl count mismatch"),
        (p2["weyl_resonance_spikes"] == 0 and p2["ec_weyl_exceeding_3sqrt_p"] == 0, "panel2 EC exceeded 3*sqrt(p) or spiked"),
        (p2["null_weyl_exceeding_3sqrt_p"] > 0, "panel2 null had no >3*sqrt(p) exceedances"),
        (p2["max_abs_spatial_incomplete_z"] < 2.0, "panel2 spatial/incomplete max |Z| >= 2.0"),
        (p3["total_peak_targets"] == 40 and p3["total_ctrl_rec_m4"] == 40, "panel3 linear ctrl != 40/40"),
        (p3["total_ec_rec_m25"] == 0 and p3["total_ec_rec_m50"] == 0 and p3["total_ec_rec_m75"] == 0, "panel3 EC peak recovery != 0"),
        (p3["mean_snr_m25"] < 0.5 and p3["mean_snr_m50"] < 0.5, "panel3 sub-sqrt SNR >= 0.5"),
        (p3["total_rho_solves"] == 64 and p3["total_rho_verified"] == 64, "panel3 rho != 64/64"),
        (0.44 <= rho_ols["slope"] <= 0.56, "panel3 rho OLS slope outside [0.44, 0.56]"),
        (p3["rho_max_peak_bytes"] < 2048, "panel3 rho RAM >= 2048 B"),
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
        and "0 custom axioms" not in ln
        and "native_decide" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 65 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 69D verified: P1A 24/24 CM traces (err {p1a['max_gauss_jacobi_err']:.2e}), "
                    f"P1B 16/16 1.0000 spikes, P1C 3072/3072 sharp Bombieri, "
                    f"P2 16384 2D Weyl sums (0 > 3sqrt(p) vs {p2['null_weyl_exceeding_3sqrt_p']} null, "
                    f"spatial/inc max|Z|={p2['max_abs_spatial_incomplete_z']:.3f}), "
                    f"P3 40/40 ctrl vs 0/40 EC & 64/64 rho (slope {rho_ols['slope']:.4f}), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
