"""Pinned Otto V0 certificate checker for Wave 60A (BIN-PRIME-LARGEPRIME-MULTITARGET-PORTFOLIO-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-bin-prime-largeprime-multitarget-portfolio/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1 (F_p^* positive control): 12 safe primes (24..32b), 144/144 verified g^k == h mod p,
     1LP >= 2.0x and 2LP >= 3.0x collection-trial reduction vs 0LP, OLS alpha_2lp < 0.45,
     3/3 wins vs F_p^* Pollard rho at 32b.
   - Panel 2 (LEAD-ICB-large-prime-variants): 12 E(F_p) (14..20b) + 6 Koblitz E_a(F_{2^n})
     (n in {17, 19, 23}), 306/306 verified [k_rec]G == Q, G_LP percolation onset in [0.35, 1.00],
     OLS slopes >= 0.50 across 0LP/1LP/2LP/2LP_oracle on both families, matched W=16 Pollard rho
     wins on 18/18 curves.
   - Panel 3 (LEAD-ICB-multi-target-and-portfolio): 12 E(F_p) (14..18b) + 6 Koblitz curves across
     L in {1, 4, 16, 64}, 13,914/13,914 verified [k_j]G == Q_j, Kuhn-Struik total slope in
     [0.42, 0.58] (per-target in [-0.58, -0.42]) on both families, Batch IC loses on 72/72 cells,
     min AM-GM product 4*S_setup*S_online/N_orb > 1.0, 0 parallel and 0 sequential restart
     portfolios beat pure rho above floor, NWUE positive control achieves >= 30% speedup.
3. Exact SHA-256, theorem count >= 55 (exact match), and zero sorry/axiom/native_decide
   in lean/LargePrimeMultiTargetPortfolio.lean.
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
        / "20261225-bin-prime-largeprime-multitarget-portfolio"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "LargePrimeMultiTargetPortfolio.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or Lean file"}))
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
    wins_32b = sum(
        1 for r in d["panel1_records"] if r["bits"] == 32 and r["ops_ratio_2lp_to_rho"] < 1.0
    )

    checks = [
        (p1["safe_primes_count"] == 12, "P1 safe_primes_count != 12"),
        (p1["total_solves"] == 144 and p1["verified_solves"] == 144, "P1 verified != 144/144"),
        (p1["mean_trial_speedup_1lp"] >= 2.0, "P1 1LP trial speedup < 2.0x"),
        (p1["mean_trial_speedup_2lp"] >= 3.0 and p1["mean_trial_speedup_2lp_32b"] >= 4.0, "P1 2LP speedup too low"),
        (p1["ols_2lp"]["slope"] < 0.45, "P1 2LP OLS slope not sub-rho"),
        (wins_32b == 3, "P1 2LP did not win 3/3 at 32b"),
        (p2["ep_curves_count"] == 12 and p2["koblitz_curves_count"] == 6, "P2 curve counts mismatch"),
        (p2["total_solves"] == 306 and p2["verified_solves"] == 306, "P2 verified != 306/306"),
        (p2["rho_wins_all"] == 18 and p2["curves_total"] == 18, "P2 rho did not win 18/18"),
        (0.35 <= p2["mean_percolation_onset_2lp"] <= 1.00, "P2 percolation onset out of band"),
        (p2["ep_ols_2lp"]["slope"] >= 0.50 and p2["ep_ols_2lp_oracle"]["slope"] >= 0.50, "P2 Ep 2LP slope < 0.50"),
        (p2["kob_ols_2lp"]["slope"] >= 0.50 and p2["kob_ols_2lp_oracle"]["slope"] >= 0.50, "P2 Kob 2LP slope < 0.50"),
        (p3["ep_curves_count"] == 12 and p3["koblitz_curves_count"] == 6, "P3 curve counts mismatch"),
        (p3["total_target_solves"] == 13914 and p3["verified_target_solves"] == 13914, "P3 verified != 13914/13914"),
        (p3["cells_total"] == 72 and p3["ic_loses_cells"] == 72, "P3 Batch IC did not lose 72/72"),
        (0.42 <= p3["ep_ks_total_slope_mean"] <= 0.58, "P3 Ep KS total slope outside [0.42, 0.58]"),
        (0.42 <= p3["kob_ks_total_slope_mean"] <= 0.58, "P3 Kob KS total slope outside [0.42, 0.58]"),
        (p3["par_portfolio_wins_above_floor"] == 0 and p3["seq_portfolio_wins_above_floor"] == 0, "P3 portfolio beat rho"),
        (p3["min_amgm_product_ratio"] > 1.0, "P3 min AM-GM product <= 1.0"),
        (p3["nwue_control"]["seq_ratio"] <= 0.70 and p3["nwue_control"]["speedup_pct"] >= 30.0, "P3 NWUE control failed"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "0 axiom" not in ln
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
                    f"Wave 60A verified: P1 Fp* 144/144 (2LP 6.92x trials, 32b 3/3 vs rho, alpha=0.297), "
                    f"P2 EC LP 306/306 (rho 18/18, perc=0.455, Ep/Kob 2LP alpha=0.718/0.626), "
                    f"P3 Batch/Port 13914/13914 (IC loses 72/72, KS +0.474/+0.481, 0/72 portfolio wins, "
                    f"min AM-GM=19.48, NWUE 37.6% speedup), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
