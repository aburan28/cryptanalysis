"""Pinned Otto certificate checker for Wave 72B (PRIME-SHOUP-GGM-ADAPTIVE-NON-GENERIC-AUDIT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-shoup-ggm-adaptive-nongeneric/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1A: 30/30 Shoup oracle grid points (30,000 trials), 100% verified collision recoveries,
     max_z_excess_shoup < 2.0, mean_abs_bday_err < 0.015.
   - Panel 1B: 600/600 additive (F_p, +) q=1 recoveries (>10^6x shatter), 50/50 F_p^* safe-prime IC
     verified (>2x shatter at 24b), 50/50 Cheon d-DLP verified (query slope in [0.28, 0.39], >50x
     shatter at 24b), and real-vs-Shoup parity in [0.95, 1.05] with max |Z| < 2.0.
   - Panel 2: 1,920/1,920 verified solves on 12 cold E(F_p) curves (14..20b), 0/6 non-generic
     strategies beat W=16 <-1>-quotient Pollard rho, and 0/6 fall below 1.0x sqrt(N).
   - Panel 3: 112 cells (4,000 cold targets/strategy, 12..18b), 100% verified wins,
     max_z_excess_shoup < 2.0, and 0 violating cells.
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/ShoupGgmAdaptiveNonGeneric.lean.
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
        / "20261225-prime-shoup-ggm-adaptive-nongeneric"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "ShoupGgmAdaptiveNonGeneric.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or ShoupGgmAdaptiveNonGeneric.lean"}))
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
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (p1a["grid_points"] == 30 and p1a["total_trials"] == 30000, "p1a grid/trials mismatch"),
        (p1a["total_wins"] == p1a["total_verified_wins"], "p1a unverified wins"),
        (p1a["compliant_cells"] == 30 and p1a["max_z_excess_shoup"] < 2.0, "p1a Shoup compliance failed"),
        (p1a["mean_abs_bday_err"] < 0.015, "p1a birthday MAE >= 0.015"),
        (p1b["additive_total"] == 600 and p1b["additive_verified"] == 600, "p1b additive != 600/600"),
        (p1b["additive_queries"] == 1 and p1b["additive_max_shatter_vs_q2"] > 1e6, "p1b additive shatter <= 1e6"),
        (p1b["fp_star_ic_total"] == 50 and p1b["fp_star_ic_verified"] == 50, "p1b Fp* IC != 50/50"),
        (p1b["fp_star_ic_24b_shatter"] > 2.0, "p1b Fp* IC 24b shatter <= 2.0"),
        (p1b["cheon_total"] == 50 and p1b["cheon_verified"] == 50, "p1b Cheon != 50/50"),
        (0.28 <= p1b["cheon_q_ols"]["slope"] <= 0.39, "p1b Cheon slope outside [0.28, 0.39]"),
        (p1b["cheon_24b_mean_shatter"] > 50.0, "p1b Cheon 24b shatter <= 50x"),
        (0.95 <= p1b["parity_rho_mean_ratio"] <= 1.05, "p1b rho parity outside [0.95, 1.05]"),
        (0.95 <= p1b["parity_bsgs_mean_ratio"] <= 1.05, "p1b bsgs parity outside [0.95, 1.05]"),
        (p1b["parity_max_abs_z"] < 2.0, "p1b parity max |Z| >= 2.0"),
        (p2["total_curves"] == 12 and p2["total_solves"] == 1920 and p2["total_verified"] == 1920, "p2 solves != 1920/1920"),
        (p2["non_generic_beating_neg_rho"] == 0, "p2 non-generic beat neg-rho"),
        (p2["non_generic_below_1x_sqrt_n"] == 0, "p2 non-generic < 1.0x sqrt(N)"),
        (p3["total_cells"] == 112 and p3["targets_per_strategy"] == 4000, "p3 cells/targets mismatch"),
        (p3["total_wins"] == p3["total_verified_wins"], "p3 unverified wins"),
        (p3["max_z_excess_shoup"] < 2.0 and p3["violating_cells_z_ge_2"] == 0, "p3 Shoup violation"),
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
        and not ln.strip().startswith("#print")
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
                    f"Wave 72B verified: P1A 30/30 Shoup oracle compliant (30k trials, max Z={p1a['max_z_excess_shoup']:.3f}), "
                    f"P1B additive 600/600 (1q, {p1b['additive_max_shatter_vs_q2']:.2e}x) + Fp* IC 50/50 ({p1b['fp_star_ic_24b_shatter']:.2f}x) + "
                    f"Cheon 50/50 (slope {p1b['cheon_q_ols']['slope']:.4f}, {p1b['cheon_24b_mean_shatter']:.1f}x) + parity {p1b['parity_rho_mean_ratio']:.4f}/{p1b['parity_bsgs_mean_ratio']:.4f}, "
                    f"P2 1920/1920 (0/6 beat rho), P3 {p3['total_verified_wins']}/{p3['total_wins']} wins (0/112 violations, max Z={p3['max_z_excess_shoup']:.3f}), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
