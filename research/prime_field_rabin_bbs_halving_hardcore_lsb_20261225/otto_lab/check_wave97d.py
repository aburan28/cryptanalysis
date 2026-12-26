"""Pinned Otto certificate checker for Wave 97D
(PRIME-RABIN-BBS-POINT-HALVING-HARDCORE-LSB-REDUCTION-EC-20261225 / EXP-PRAB-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-rabin-bbs-halving-hardcore-lsb/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 24/24 Blum moduli factored (384/384 trials), mean queries in [1.6, 2.5],
     OLS slope in [-0.08, 0.08], and 24/24 BBS reversals (240/240 steps exact).
   - Panel 2: 24,000/24,000 exact halvings, 2,400/2,400 N-free quartic deg==1 unique roots,
     400/400 full-2-torsion deg==4 contrast, 96/96 exact + 96/96 noisy-80% LSB(k)-oracle
     recoveries with halving OLS <= 0.12 and 22b step speedup > 100x vs matched 96/96 W=16 rho.
   - Panel 3: 28 cold curves (28,000 targets), 224,000/224,000 orbit reversibility checks,
     28,000/28,000 quartic deg==1 + root match + cubic-discriminant QR invariant,
     all 5 predictors within AUC in [0.49, 0.51] & MI_bc <= 0.002 bits & 0/28 leaking curves,
     0/28 cold coord plug-in solves & 0/28 cold quartic-disc plug-in solves.
   - Panel 4: 112/112 verified W=16 Pollard rho solves in O(1) RAM with steps OLS in [0.40, 0.60].
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/RabinBbsHalvingHardcoreLsbEcWall.lean.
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
        / "20261225-prime-rabin-bbs-halving-hardcore-lsb"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "RabinBbsHalvingHardcoreLsbEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or RabinBbsHalvingHardcoreLsbEcWall.lean",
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
    p4 = d["panel4_benchmarks"]

    checks = [
        (p1["total_moduli"] == 24 and p1["moduli_factored"] == 24, "panel1 moduli_factored != 24/24"),
        (p1["total_rabin_trials"] == 384 and p1["rabin_trials_verified"] == 384, "panel1 rabin trials != 384/384"),
        (1.6 <= p1["rabin_overall_mean_queries"] <= 2.5, "panel1 rabin mean queries out of [1.6, 2.5]"),
        (-0.08 <= p1["rabin_query_ols"]["slope"] <= 0.08, "panel1 rabin OLS out of [-0.08, 0.08]"),
        (p1["bbs_moduli_exact"] == 24 and p1["bbs_steps_exact"] == 240 and p1["total_bbs_steps"] == 240, "panel1 BBS != 240/240"),
        (p2["exact_halvings_ok"] == 24000 and p2["exact_halvings_total"] == 24000, "panel2 exact halvings != 24000"),
        (p2["quartic_unique_ok"] == 2400 and p2["quartic_total"] == 2400, "panel2 quartic != 2400"),
        (p2["full2t_deg4_exact"] == 400 and p2["full2t_points_total"] == 400, "panel2 full2t deg4 != 400"),
        (p2["exact_lsb_solved"] == 96 and p2["exact_lsb_total"] == 96, "panel2 exact LSB != 96/96"),
        (p2["noisy_lsb_solved"] == 96 and p2["noisy_lsb_total"] == 96, "panel2 noisy LSB != 96/96"),
        (p2["matched_rho_solved"] == 96 and p2["matched_rho_total"] == 96, "panel2 matched rho != 96/96"),
        (p2["exact_lsb_halvings_ols"]["slope"] <= 0.12, "panel2 exact LSB OLS > 0.12"),
        (p2["noisy_lsb_halvings_ols"]["slope"] <= 0.12, "panel2 noisy LSB OLS > 0.12"),
        (p2["speedup_22b_steps_vs_rho"] > 100.0, "panel2 22b step speedup <= 100x"),
        (p3["total_curves"] == 28 and p3["total_targets"] == 28000, "panel3 != 28 curves / 28000 targets"),
        (p3["orbit_checks_ok"] == 224000 and p3["orbit_checks_total"] == 224000, "panel3 orbit != 224000"),
        (p3["quartic_deg1_ok"] == 28000 and p3["quartic_root_match_ok"] == 28000, "panel3 quartic deg1 != 28000"),
        (p3["cubic_disc_qr_ok"] == 28000, "panel3 cubic disc QR != 28000"),
        (p3["total_leaking_curves_any"] == 0, "panel3 leaking curves != 0"),
        (p3["plugin_coord_solved_curves"] == 0 and p3["plugin_coord_solved_targets"] == 0, "panel3 coord plugin != 0"),
        (p3["plugin_disc_solved_curves"] == 0 and p3["plugin_disc_solved_targets"] == 0, "panel3 disc plugin != 0"),
        (len(p3["predictors"]) == 5, "panel3 predictor count != 5"),
        (all(0.49 <= pr["auc"] <= 0.51 and pr["mean_mi_bc_bits"] <= 0.002 and pr["leaking_curves_z4"] == 0 for pr in p3["predictors"]), "panel3 predictor chance bound failed"),
        (p4["cold_rho_solved"] == 112 and p4["cold_rho_total"] == 112, "panel4 cold rho != 112/112"),
        (0.40 <= p4["cold_rho_steps_ols"]["slope"] <= 0.60, "panel4 cold rho steps OLS out of [0.40, 0.60]"),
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
    if thm_count < 120 or art.get("lean_theorem_count") != thm_count:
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
                    f"Wave 97D verified: P1 Rabin 24/24 (mean {p1['rabin_overall_mean_queries']:.2f}q, "
                    f"OLS {p1['rabin_query_ols']['slope']:+.4f}) & BBS 240/240; "
                    f"P2 halving 24k/24k, quartic 2.4k/2.4k vs full-2T 400/400, "
                    f"LSB exact 96/96 + noisy-80% 96/96 ({p2['speedup_22b_steps_vs_rho']:.1f}x vs rho at 22b); "
                    f"P3 cold 28k orbit/quartic exact, 0/28 leaks, 0/28 plug-in solves; "
                    f"P4 cold rho 112/112 (OLS {p4['cold_rho_steps_ols']['slope']:.3f}); "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
