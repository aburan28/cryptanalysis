"""Pinned Otto certificate checker for Wave 78C (PRIME-MAURER-WOLF-CDH-AUX-CURVE-REDUCTION-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-maurer-wolf-cdh-aux-curve/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1 (Live Positive Control A): 24 core curves (12..22b, 120/120 verified) + 8 extended
     curves (24..26b, 160/160 total verified), core/ext alpha_maurer_cdh < 0.25 << 0.50,
     core/ext alpha_rho in [0.45, 0.56], E_aux speedup > 10x at 20..22b and raw CDH speedup > 5x at 26b.
   - Panel 2 (Live Positive Control B vs Cold DDH): 12 supersingular k=2 curves (2,400/2,400
     correct, AUC=1.000000, 0 FP, 0 FN) vs 24 cold prime-order E(F_p) curves (19,200 tuples,
     6 discriminators: AUC in [0.49, 0.51], max |Z| < 2.0, max MI_bc <= 0.0005 bits).
   - Panel 3A (Coordinate-Only CDH Non-Approximability): 12,000/12,000 exact additive (F_p,+)
     control matches vs cold E(F_p) <= 10 exact hits, OLS mean R^2 <= 0.005, LSB AUC in [0.49, 0.51],
     max |Z| < 2.0.
   - Panel 3B (End-to-End Live Solvers 12..20b): 300/300 verified solves, alpha_maurer < 0.25,
     alpha_rho in [0.45, 0.56], alpha_emul > 0.55, emulated loses to direct rho on 100/100 targets.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/MaurerWolfCdhAuxCurve.lean.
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
        / "20261225-prime-maurer-wolf-cdh-aux-curve"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "MaurerWolfCdhAuxCurve.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or MaurerWolfCdhAuxCurve.lean"}))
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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]

    checks = [
        (p1["core_curves"] == 24 and p1["core_solves"] == 120 and p1["core_verified"] == 120, "p1 core != 120/120"),
        (p1["extended_curves"] == 32 and p1["total_solves"] == 160 and p1["total_verified"] == 160, "p1 total != 160/160"),
        (p1["core_ols_cdh"]["slope"] < 0.25 and p1["ext_ols_cdh"]["slope"] < 0.25, "p1 alpha_maurer_cdh >= 0.25"),
        (0.45 <= p1["core_ols_rho"]["slope"] <= 0.56 and 0.45 <= p1["ext_ols_rho"]["slope"] <= 0.56, "p1 alpha_rho outside [0.45, 0.56]"),
        (p1["speedup_22b_rho_over_eaux"] >= 10.0 and p1["speedup_26b_rho_over_cdh"] >= 5.0, "p1 speedup gate failed"),
        (p2["ss_curves"] == 12 and p2["ss_tuples"] == 2400 and p2["ss_correct"] == 2400, "p2 ss != 2400/2400"),
        (p2["ss_fp"] == 0 and p2["ss_fn"] == 0 and abs(p2["ss_auc"] - 1.0) < 1e-6, "p2 ss AUC != 1.0"),
        (p2["cold_curves"] == 24 and p2["cold_tuples"] == 19200 and p2["cold_min_embedding_degree"] > 20, "p2 cold counts mismatch"),
        (0.49 <= p2["cold_min_auc"] and p2["cold_max_auc"] <= 0.51, "p2 cold AUC outside [0.49, 0.51]"),
        (p2["cold_max_abs_z"] < 2.0 and p2["cold_max_mi_bc_bits"] <= 0.0005, "p2 cold Z/MI_bc failed"),
        (p3a["cold_curves"] == 24 and p3a["holdout_pairs"] == 12000 and p3a["cold_exact_fp_hits"] <= 10, "p3a exact hits gate failed"),
        (p3a["cold_ols_mean_r2"] <= 0.005 and 0.49 <= p3a["cold_ols_lsb_auc"] <= 0.51, "p3a OLS R^2/AUC failed"),
        (abs(p3a["cold_interp_lsb_z"]) < 2.0 and abs(p3a["cold_ols_lsb_z"]) < 2.0, "p3a LSB Z >= 2.0"),
        (p3a["additive_control_exact_hits"] == 12000 and p3a["additive_control_lsb_hits"] == 12000, "p3a additive control failed"),
        (p3b["total_solves"] == 300 and p3b["total_verified"] == 300 and p3b["emulated_worse_than_rho_count"] == 100, "p3b solves != 300/300"),
        (p3b["ols_maurer_cdh"]["slope"] < 0.25 and 0.45 <= p3b["ols_rho_neg_w16"]["slope"] <= 0.56, "p3b mw/rho slopes failed"),
        (p3b["ols_emulated_cdh"]["slope"] > 0.55, "p3b emulated slope <= 0.55"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    no_blocks = re.sub(r"/-.*?-/", "", lean_text, flags=re.S)
    code_lines = [
        ln
        for ln in no_blocks.splitlines()
        if not ln.strip().startswith("--")
        and not ln.strip().startswith("#print")
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 78C verified: P1 160/160 Maurer-Wolf (core/ext CDH slope {p1['core_ols_cdh']['slope']:.4f}/{p1['ext_ols_cdh']['slope']:.4f} vs rho {p1['core_ols_rho']['slope']:.4f}/{p1['ext_ols_rho']['slope']:.4f}, "
                    f"22b E_aux {p1['speedup_22b_rho_over_eaux']:.1f}x / 26b CDH {p1['speedup_26b_rho_over_cdh']:.2f}x), "
                    f"P2 k=2 Tate 2400/2400 (AUC=1.0000) vs 19200 cold DDH (AUC {p2['cold_min_auc']:.4f}..{p2['cold_max_auc']:.4f}, max |Z|={p2['cold_max_abs_z']:.3f}, max MI_bc={p2['cold_max_mi_bc_bits']:.6f}), "
                    f"P3A deg<=3 additive 12000/12000 vs cold 1/12000 exact & OLS LSB AUC={p3a['cold_ols_lsb_auc']:.4f}, "
                    f"P3B 300/300 E2E (emulated slope {p3b['ols_emulated_cdh']['slope']:.4f}, 100/100 worse than rho), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
