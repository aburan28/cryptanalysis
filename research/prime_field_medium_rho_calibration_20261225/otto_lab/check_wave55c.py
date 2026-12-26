"""Pinned Otto V0-certificate checker for Wave 55C (PRIME-MEDIUM-RHO-CALIBRATION-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-medium-rho-calibration/results.json,
   SEEDS.json, and lean/PrimeMediumRhoCalibration.lean.
2. All preregistered Panel 1 integrity gates:
   - 28 prime-order curves (20..44b), 888/888 verified solves, 592/592 independent
     DP-trail replay certificates, 48/48 bit-exact A/A replays (mean ratio 1.0),
   - medium-tier (32..44b) rho.negation total_ops/floor_neg <= 1.10 (1.0605x),
   - R(N) = 1 + c/N^beta fit R^2 >= 0.90.
3. All preregistered Panel 2 integrity gates:
   - 5 prime-order curves (12..14b), 30 normal cells + 5 degraded controls,
   - max doubly-stochastic error < 1e-12 (exact 0.0),
   - max Fourier vs sparse Lanczos |lambda_2| error < 1e-8 (2.16e-9),
   - 8960/8960 verified Teske walks, degraded control spectral gap < 1e-3.
4. Lean 4 theorem count >= 35 (== 61) with zero sorry/axiom/native_decide.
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
        / "20261225-prime-medium-rho-calibration"
        / "results.json"
    )
    seeds_path = study_dir / "SEEDS.json"
    lean_path = study_dir / "lean" / "PrimeMediumRhoCalibration.lean"

    for p in (res_path, seeds_path, lean_path):
        if not p.is_file():
            print(json.dumps({"status": "reject", "detail": f"missing {p.name}"}))
            return

    res_sha = sha256_file(res_path)
    seeds_sha = sha256_file(seeds_path)
    lean_sha = sha256_file(lean_path)

    if art.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}))
        return
    if art.get("seeds_sha256") != seeds_sha:
        print(json.dumps({"status": "reject", "detail": f"seeds_sha256 mismatch: {seeds_sha}"}))
        return
    if art.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}))
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]

    checks = [
        (p1["total_curves"] == 28, "panel1 total_curves != 28"),
        (p1["total_solves"] == 888 and p1["total_verified"] == 888, "panel1 solves != 888/888"),
        (
            p1["total_rho_solves"] == 592 and p1["total_rho_replay_verified"] == 592,
            "panel1 rho replay != 592/592",
        ),
        (
            p1["aa_control_runs"] == 48
            and p1["aa_control_exact"] == 48
            and abs(p1["aa_control_mean_ratio"] - 1.0) < 1e-12,
            "panel1 A/A control failed",
        ),
        (p1["medium_neg_within_110_gate"] is True, "medium_neg_within_110_gate != true"),
        (
            p1["medium_rho_neg_total_over_floor"]["mean"] <= 1.10,
            "medium rho.negation total/floor > 1.10",
        ),
        (
            p1["finite_size_fits"]["rho_neg_total_fixed_1"]["r2"] >= 0.90,
            "finite-size fit R^2 < 0.90",
        ),
        (p2["total_curves"] == 5 and p2["normal_cells"] == 30 and p2["degraded_control_cells"] == 5, "panel2 cell counts mismatch"),
        (p2["max_stochastic_err"] < 1e-12, "panel2 stochastic error >= 1e-12"),
        (p2["max_lam2_crosscheck_err"] < 1e-8, "panel2 lam2 crosscheck err >= 1e-8"),
        (
            p2["teske_total_runs"] == 8960 and p2["teske_total_verified"] == 8960,
            "panel2 teske solves != 8960/8960",
        ),
        (p2["degraded_control_mean_gap"] < 1e-3, "degraded control gap >= 1e-3"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln
    ]
    if re.search(r"\b(sorry|axiom|native_decide)\b", "\n".join(code_lines)):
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
                    f"Wave 55C verified: 888/888 solves, 592/592 DP replays, 48/48 A/A exact, "
                    f"med rho.neg={p1['medium_rho_neg_total_over_floor']['mean']:.4f}x <= 1.10x, "
                    f"35 Panel 2 cells err<={p2['max_lam2_crosscheck_err']:.2e}, "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
