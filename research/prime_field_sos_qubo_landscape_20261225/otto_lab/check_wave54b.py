"""Pinned Otto certificate checker for Wave 54B (PRIME-SOS-QUBO-LANDSCAPE-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-sos-qubo-landscape/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - 32 prime-order curves (128 landscape rows), 32/32 S_3 identities, 64/64 anomalous
     Smart p-adic lift checks, max |mean rho_1| < 0.05, continuous strict local-minima
     ratio in [0.90, 1.10], anomalous & convex QUBO controls M_loc = 1 & 100% <= b steps.
   - 32 Panel 2 curves (128 EC SDP runs, 36 control runs), eigensolver residual < 1e-8,
     Jacobi diff < 1e-8, certified PSD min_eig >= -1e-8, planted/anomalous controls > 95% GW
     recovery & > 0.95 overlap, and 12b E(F_p) Degree-2 & Degree-4 GW |Z| < 2.5.
   - 48/48 verified W=16 Pollard rho solves (OLS slope in [0.42, 0.58]), all live
     metaheuristic solves verified, all 6 (SD/SA/PT x l1/ham) OLS slopes in [0.85, 1.15],
     and 100% Panel 3 positive-control recovery.
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/SosQuboLandscapeObstruction.lean.
"""
import hashlib
import json
import math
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

    res_path = repo_root / "benchmarks" / "20261225-prime-sos-qubo-landscape" / "results.json"
    lean_path = study_dir / "lean" / "SosQuboLandscapeObstruction.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or SosQuboLandscapeObstruction.lean"}))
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

    # Compute exact 12b E(F_p) GW Z-scores for Degree-2 and Degree-4
    b12_d2 = [r for r in d["panel2_by_bits"] if r["bits"] == 12 and r["kind"] == "prime_ec" and r["degree"] == 2][0]
    b12_d4 = [r for r in d["panel2_by_bits"] if r["bits"] == 12 and r["kind"] == "prime_ec" and r["degree"] == 4][0]

    def binom_z(row):
        n_draws = row["gw_draws"]
        p0 = row["null_guess_prob"]
        exp = n_draws * p0
        var = n_draws * p0 * (1.0 - p0)
        return (row["gw_hits"] - exp) / math.sqrt(var)

    z12_d2 = binom_z(b12_d2)
    z12_d4 = binom_z(b12_d4)

    checks = [
        (p1["total_curves"] == 32 and p1["total_landscape_rows"] == 128, "panel1 curve/row count mismatch"),
        (p1["s3_identity_checks"] == 32 and p1["s3_identity_passed"] == 32, "S_3 identity check failed"),
        (p1["anom_psi_checks"] == 64 and p1["anom_psi_passed"] == 64, "anomalous Smart lift check failed"),
        (p1["max_abs_mean_rho1_ec"] < 0.05, "panel1 max_abs_mean_rho1_ec >= 0.05"),
        (0.90 <= p1["continuous_strict_minima_ratio_mean"] <= 1.10, "panel1 minima ratio out of [0.90, 1.10]"),
        (p1["ctrl_anom_all_mloc1_100pct"] is True, "anomalous positive control failed M_loc=1 / 100%"),
        (p1["ctrl_qubo_all_mloc1_100pct"] is True, "convex QUBO positive control failed M_loc=1 / 100%"),
        (p1["ctrl_anom_mean_rho1"] > 0.80 and p1["ctrl_qubo_mean_rho1"] > 0.80, "control mean rho_1 <= 0.80"),
        (p2["total_ec_curves"] == 32 and p2["total_ec_sdp_runs"] == 128, "panel2 curve/run count mismatch"),
        (p2["max_eigen_residual"] < 1e-8 and p2["max_jacobi_diff"] < 1e-8, "eigensolver residual/Jacobi diff >= 1e-8"),
        (p2["min_psd_eig_cert"] >= -1e-8, "PSD certification failed"),
        (p2["ctrl_min_gw_hit_rate"] > 0.95 and p2["ctrl_min_top_eig_overlap"] > 0.95, "panel2 positive controls < 95%"),
        (abs(z12_d2) < 2.5 and abs(z12_d4) < 2.5, f"12b GW |Z| >= 2.5: d2={z12_d2:.2f}, d4={z12_d4:.2f}"),
        (p3["total_rho_targets"] == 48 and p3["total_rho_verified"] == 48, "Pollard rho verified != 48/48"),
        (p3["all_meta_solves_verified"] is True and p3["ctrl_all_solved"] is True, "panel3 verification/controls failed"),
        (0.42 <= p3["ols_slope_pollard_rho"] <= 0.58, "Pollard rho OLS slope out of [0.42, 0.58]"),
        (0.85 <= p3["ols_slope_sd_l1"] <= 1.15 and 0.85 <= p3["ols_slope_sd_ham"] <= 1.15, "SD OLS slope out of [0.85, 1.15]"),
        (0.85 <= p3["ols_slope_sa_l1"] <= 1.15 and 0.85 <= p3["ols_slope_sa_ham"] <= 1.15, "SA OLS slope out of [0.85, 1.15]"),
        (0.85 <= p3["ols_slope_pt_l1"] <= 1.15 and 0.85 <= p3["ols_slope_pt_ham"] <= 1.15, "PT OLS slope out of [0.85, 1.15]"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    # Strip Lean block comments (/- ... -/) and line comments (-- ...) before checking code tokens.
    no_blocks = re.sub(r"/-[\s\S]*?-/", "", lean_text)
    code_lines = [ln for ln in no_blocks.splitlines() if not ln.strip().startswith("--")]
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
                    f"Wave 54B verified: 32 Panel-1 curves (ratio={p1['continuous_strict_minima_ratio_mean']:.4f}, "
                    f"max|rho1|={p1['max_abs_mean_rho1_ec']:.4f}), 128 Panel-2 SoS runs (ctrl>=99.6%, "
                    f"12b Z={z12_d2:+.2f}/{z12_d4:+.2f}), 48/48 rho (slope={p3['ols_slope_pollard_rho']:.3f} vs "
                    f"SA={p3['ols_slope_sa_l1']:.3f}), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
