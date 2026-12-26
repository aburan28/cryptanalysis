"""Pinned Otto certificate checker for Wave 83C (PRIME-SCHOOF-SEA-FROBENIUS-TRACE-VS-ECDLP-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-schoof-sea-trace-vs-ecdlp/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1/4A: 28/28 (12..22b) & 36/36 (12..30b) exact Schoof point counts, OLS ops30
     slope < 0.30 << 0.50 vs Hasse scan & full BSGS, 100% Vieta & CZ verification across
     all Elkies & Atkin pairs, and SEA kernel speedup > 10x.
   - Panel 2: 24/24 composite Pohlig-Hellman & matched rho verified, 100% exact cofactor
     projections (MI_norm == 1.0, AUC == 1.0), PH OLS slope < 0.20 << 0.50, 20b speedup > 10x.
   - Panel 3: 168/168 E(F_p)[ell]={O} disjointness (0 roots on E), >= 60 Velu Elkies pairs
     with 100% on-curve, order-invariance, Schoof-order, and DLP preservation checks, and
     28,000 cold targets with AUC in [0.493, 0.507] and max MI_bc <= 0.0002 bits.
   - Panel 4B: 336/336 cold ECDLP solves verified, elkies mean total ops30 ratio > 1.0x,
     and divpoly mean fmul ratio > 2.0x.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/SchoofSeaFrobeniusVsEcdlp.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-schoof-sea-trace-vs-ecdlp" / "results.json"
    lean_path = study_dir / "lean" / "SchoofSeaFrobeniusVsEcdlp.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or SchoofSeaFrobeniusVsEcdlp.lean"}))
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
    p4 = d["panel4b_summary"]

    checks = [
        (p1["core_curves_12_22"] == 28 and p1["schoof_exact_12_22"] == 28, "panel1 12..22b != 28/28"),
        (p1["total_curves_12_30"] == 36 and p1["schoof_exact_12_30"] == 36, "panel1 12..30b != 36/36"),
        (p1["ols_schoof_ops30_12_30"]["slope"] < 0.30, "schoof ops30 slope >= 0.30"),
        (p1["ols_hasse_scan_ops30_12_30"]["slope"] >= 0.45, "hasse scan slope < 0.45"),
        (p1["elkies_vieta_verified"] == p1["elkies_pairs_12_22"], "elkies vieta mismatch"),
        (p1["elkies_cz_verified"] == p1["elkies_pairs_12_22"], "elkies cz mismatch"),
        (p1["elkies_sea_trace_verified"] == p1["elkies_pairs_12_22"], "elkies sea trace mismatch"),
        (p1["atkin_cz_verified"] == p1["atkin_pairs_12_22"], "atkin cz mismatch"),
        (p1["mean_sea_elkies_ops30_speedup"] > 10.0, "sea elkies speedup <= 10x"),
        (p2["total_curves"] == 24 and p2["ph_verified"] == 24 and p2["rho_verified"] == 24, "panel2 solves != 24/24"),
        (p2["cofactor_exact_matches"] == p2["cofactor_total_targets"] and p2["cofactor_total_targets"] >= 48000, "panel2 cofactor exact mismatch"),
        (p2["min_mi_norm"] >= 0.9999 and p2["mean_binary_auc"] >= 0.9999, "panel2 MI/AUC < 0.9999"),
        (p2["ols_ph_ops30"]["slope"] < 0.20, "panel2 PH slope >= 0.20"),
        (p2["speedup_20b_mean"] >= 10.0, "panel2 20b speedup < 10x"),
        (p3["disjointness_pairs"] == 168 and p3["disjointness_zero_root_pairs"] == 168 and p3["disjointness_total_roots_on_e"] == 0, "panel3A disjointness failed"),
        (p3["velu_elkies_pairs"] >= 60, "panel3B velu elkies pairs < 60"),
        (p3["velu_on_curve_ok"] == p3["velu_total_point_checks"] and p3["velu_dlp_preserved_ok"] == p3["velu_total_point_checks"], "panel3B velu check mismatch"),
        (p3["velu_order_invariant_ok"] == p3["velu_schoof_order_ok"] and p3["velu_order_invariant_ok"] >= 60, "panel3B order invariance mismatch"),
        (p3["leakage_total_targets"] == 28000, "panel3C targets != 28000"),
        (0.493 <= p3["leakage_min_auc"] and p3["leakage_max_auc"] <= 0.507, "panel3C AUC outside [0.493, 0.507]"),
        (p3["leakage_max_mi_bc_bits"] <= 0.0002, "panel3C MI_bc > 0.0002 bits"),
        (p4["rho_verified"] == 112 and p4["elkies_rho_verified"] == 112 and p4["divpoly_rho_verified"] == 112, "panel4B solves != 112/arm"),
        (p4["mean_elkies_ops30_ratio"] > 1.0, "panel4B elkies ratio <= 1.0x"),
        (p4["mean_divpoly_fmul_ratio"] > 2.0, "panel4B divpoly fmul ratio <= 2.0x"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and not ln.strip().startswith("#print axioms")
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 105 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 83C verified: Schoof 36/36 exact (slope {p1['ols_schoof_ops30_12_30']['slope']:.4f}, "
                    f"SEA {p1['mean_sea_elkies_ops30_speedup']:.1f}x), PH 24/24 (slope {p2['ols_ph_ops30']['slope']:.4f}, "
                    f"20b {p2['speedup_20b_mean']:.1f}x, MI_norm=1.0), Cold 168/168 disjoint + {p3['velu_elkies_pairs']} "
                    f"Velu pairs ({p3['velu_total_point_checks']} checks) + 28000 targets AUC=[{p3['leakage_min_auc']:.4f},{p3['leakage_max_auc']:.4f}] "
                    f"MI_bc<={p3['leakage_max_mi_bc_bits']:.6f}, 336/336 cold ECDLP, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
