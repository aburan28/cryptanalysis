"""Pinned Otto certificate checker for Wave 99C (EXP-PHRO-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-swu-hash-to-curve-oblivious-dlog/results.json.
2. All preregistered Panel 1, Panel 2, Panel 3A, Panel 3B, and Panel 4 integrity gates:
   - P1: 24 curves, 24,000/24,000 on-curve, 24,000/24,000 round-trip & sound, max_fiber <= 4,
     0 fibers > 4, fwd_ops_ols < 0.20, inv_ops_ols < 0.20
   - P2: 24/24 O(1) trapdoor recovery (ols <= 0.05), 240/240 Pedersen equivocations & extractions
   - P3A: 28 cold curves, 28,000 cold targets, 0/28 leaked, AUC in [0.49, 0.51], MI_bc <= 0.005,
     global max |Z| < 4.2
   - P3B: 16 small curves, 0 fibers > 4, 100% SWU^-1 match, mean coverage in [0.34, 0.44],
     two-call coverage == 1.0, chi2_1N in [0.80, 1.25], 0/28 cold dlog & Pedersen breaks
   - P4: 112/112 verified W=16 negation Pollard rho solves (OLS in [0.44, 0.56]),
     0/28 trapdoor cold solves, 0/28 SWU^-1 cold solves
3. Exact SHA-256, theorem count >= 140, and zero sorry/axiom/native_decide in
   lean/SwuHashToCurveObliviousDlogWall.lean.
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
        / "20261225-prime-swu-hash-to-curve-oblivious-dlog"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "SwuHashToCurveObliviousDlogWall.lean"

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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["total_curves"] == 24 and p1["total_evals"] == 24000, "P1 curve/eval count mismatch"),
        (p1["total_on_curve_ok"] == 24000, "P1 on-curve < 24,000"),
        (p1["total_roundtrip_ok"] == 24000 and p1["total_rec_sound_ok"] == 24000, "P1 roundtrip < 24,000"),
        (p1["max_fiber_global"] <= 4 and p1["total_fibers_gt4"] == 0, "P1 fiber > 4"),
        (p1["fwd_ops_ols"] < 0.20 and p1["inv_ops_ols"] < 0.20, "P1 OLS >= 0.20"),
        (p2["total_curves"] == 24 and p2["total_dlog_recovered"] == 24, "P2 trapdoor < 24/24"),
        (p2["trapdoor_ops_ols"] <= 0.05, "P2 trapdoor OLS > 0.05"),
        (p2["total_pedersen_trials"] == 240 and p2["total_pedersen_equivocations_ok"] == 240, "P2 Pedersen equiv < 240"),
        (p2["total_pedersen_extractions_ok"] == 240, "P2 Pedersen extract < 240"),
        (p3a["total_curves"] == 28 and p3a["total_targets"] == 28000, "P3A curve/target count mismatch"),
        (p3a["curves_leaked"] == 0, "P3A cold leakage detected"),
        (0.49 <= p3a["pooled_mean_auc"] <= 0.51, "P3A mean AUC outside [0.49, 0.51]"),
        (p3a["pooled_mean_mi_bc"] <= 0.005, "P3A mean MI_bc > 0.005"),
        (p3a["global_max_abs_z"] < 4.2, "P3A max |Z| >= 4.2"),
        (p3b["total_small_curves"] == 16 and p3b["total_small_fibers_gt4"] == 0, "P3B small fibers > 4"),
        (p3b["small_all_inv_match"] is True, "P3B small SWU^-1 mismatch"),
        (0.34 <= p3b["mean_image_coverage"] <= 0.44, "P3B coverage outside [0.34, 0.44]"),
        (p3b["mean_two_call_coverage"] == 1.0, "P3B two-call coverage != 1.0"),
        (0.80 <= p3b["mean_two_call_1n_chi2_red"] <= 1.25, "P3B two-call chi2_1N outside [0.80, 1.25]"),
        (p3b["cold_dlog_breaks"] == 0 and p3b["cold_pedersen_breaks"] == 0, "P3B cold break != 0"),
        (p4["total_rho_targets"] == 112 and p4["total_rho_verified"] == 112, "P4 rho < 112/112"),
        (0.44 <= p4["rho_ops_ols"] <= 0.56, "P4 rho OLS outside [0.44, 0.56]"),
        (p4["trapdoor_cold_solves"] == 0 and p4["swu_inv_cold_solves"] == 0, "P4 cold control mismatch"),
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
        if not ln.strip().startswith("--") and not ln.strip().startswith("/-") and "0 sorry" not in ln and "NO `native_decide`" not in ln and "no `native_decide`" not in ln and "no custom axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 140 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 99C verified: P1 24k/24k SWU & SWU^-1 (max fiber 4, inv OLS={p1['inv_ops_ols']:.4f}), "
                    f"P2 24/24 trapdoor & 240/240 Pedersen, P3A 0/28 cold leaks (max |Z|={p3a['global_max_abs_z']:.3f}, "
                    f"AUC={p3a['pooled_mean_auc']:.4f}), P3B 16/16 cov={p3b['mean_image_coverage']:.4f} & 0/28 cold breaks, "
                    f"P4 112/112 rho (OLS={p4['rho_ops_ols']:.4f}), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
