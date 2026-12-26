#!/usr/bin/env python3
"""Pinned Otto certificate verifier for Wave 78D (PRIME-TATE-CURVE-TROPICAL-VALUATION-COLLAPSE-20261225)."""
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

    res_path = repo_root / "benchmarks" / "20261225-prime-tate-curve-tropical-valuation" / "results.json"
    lean_path = study_dir / "lean" / "TateCurveTropicalValuation.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or TateCurveTropicalValuation.lean"}))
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
    p1a = d["panel1a_cusp"]
    p1b = d["panel1b_node"]
    p2 = d["panel2_tate"]
    p3 = d["panel3_cold_fp"]

    checks = [
        (d["experiment"] == "PRIME-TATE-CURVE-TROPICAL-VALUATION-COLLAPSE-20261225", "experiment mismatch"),
        (d["falsifier_triggered"] is False and d["verdict"] == "CLOSED_OBSTRUCTED", "verdict != CLOSED_OBSTRUCTED"),
        (d["elapsed_s"] < 20.0, "elapsed_s >= 20s"),
        # Panel 1A: Cuspidal cubic
        (p1a["total_hom_pairs"] == 4200 and p1a["total_hom_exact"] == 4200, "P1A cusp hom != 4200/4200"),
        (p1a["total_targets"] == 84 and p1a["o1_verified"] == 84 and p1a["rho_verified"] == 84, "P1A cusp DLP != 84/84"),
        (abs(p1a["o1_ols"]["slope"]) <= 0.05, "P1A o1 slope > 0.05"),
        (p1a["speedup_18b_ops"] >= 100.0 and p1a["speedup_24b_ops"] >= 1000.0, "P1A speedup below target"),
        # Panel 1B: Split nodal cubic
        (p1b["total_hom_pairs"] == 3200 and p1b["total_hom_exact"] == 3200, "P1B node hom != 3200/3200"),
        (p1b["total_targets"] == 48 and p1b["ic_verified"] == 48 and p1b["rho_verified"] == 48, "P1B node DLP != 48/48"),
        (p1b["ic_ols"]["slope"] < 0.35, "P1B ic slope >= 0.35"),
        (p1b["ic_beats_rho_ops_26_30"] == p1b["total_26_30"] == 6, "P1B ic does not beat rho ops at 26..30b"),
        (p1b["ic_beats_rho_wall_26_30"] == p1b["total_26_30"] == 6, "P1B ic does not beat rho wall at 26..30b"),
        # Panel 2: ell-adic Tate curve
        (p2["total_curves"] == 16 and p2["delta_exact_count"] == 16, "P2 delta != 16/16"),
        (p2["total_eq_checked"] == 320 and p2["total_eq_exact"] == 320, "P2 eq != 320/320"),
        (p2["total_hom_checked"] == 480 and p2["total_hom_exact"] == 480, "P2 hom != 480/480"),
        (p2["total_trop_hom_exact"] == 480, "P2 trop hom != 480/480"),
        (p2["total_dlp_checked"] == 320 and p2["total_dlp_mod_n_exact"] == 320, "P2 dlp mod n != 320/320"),
        # Panel 3: Cold prime-order E(F_p)
        (p3["total_curves"] == 32 and p3["good_reduction_count"] == 32, "P3A good reduction != 32/32"),
        (p3["bad_lifts_verified"] == 32 and p3["crt_total_targets"] == 10240, "P3B lifts/targets mismatch"),
        (p3["canon_mi_bc_mod_n"] < 0.001 and p3["canon_mi_bc_lsb"] < 0.001, "P3B canon MI_bc >= 0.001"),
        (p3["crt_mi_bc_mod_n"] < 0.001 and p3["crt_mi_bc_lsb"] < 0.001, "P3B crt MI_bc >= 0.001"),
        (0.49 <= p3["canon_auc_lsb"] <= 0.51 and 0.49 <= p3["crt_auc_lsb"] <= 0.51, "P3B AUC outside [0.49, 0.51]"),
        (max(p3["canon_max_z_mod_n"], p3["canon_max_z_lsb"], p3["crt_max_z_mod_n"], p3["crt_max_z_lsb"]) < 2.0, "P3B max |Z| >= 2.0"),
        (p3["total_trop_triples"] == 12800 and p3["total_trop_000"] == 12800 and p3["total_trop_pruned"] == 0, "P3C trop pruning != 0"),
        (p3["min_trop_term_count"] >= 6, "P3C min trop terms < 6"),
        (p3["total_rho_targets"] == 112 and p3["total_rho_verified"] == 112, "P3C rho verified != 112/112"),
        (p3["total_s3_ic_targets"] == 56 and p3["total_s3_ic_verified"] == 56, "P3C s3_ic verified != 56/56"),
        (p3["s3_ic_loses_to_rho_count"] == p3["e2e_curves"] == 28, "P3C s3_ic did not lose 28/28"),
        (0.46 <= p3["rho_ols"]["slope"] <= 0.54, "P3C rho slope outside [0.46, 0.54]"),
        (p3["s3_ic_ols"]["slope"] >= 0.65, "P3C s3_ic slope < 0.65"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--")
        and "Zero sorry" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|admit|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/admit/axiom/native_decide in Lean"}))
        return
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(json.dumps({
        "status": "accept",
        "score": 1000,
        "detail": (
            f"Wave 78D verified: P1A cusp 4200/4200 hom 84/84 O(1) ({p1a['speedup_24b_ops']:.1f}x at 24b); "
            f"P1B node 3200/3200 hom 48/48 IC (slope {p1b['ic_ols']['slope']:.4f}, {p1b['speedup_30b_ops']:.2f}x ops at 30b); "
            f"P2 Tate 16/16 delta 320/320 eq 480/480 hom 320/320 O(1) k mod n; "
            f"P3 cold 32/32 n=0, 10240 CRT MI_bc=0.0000 AUC={p3['canon_auc_lsb']:.4f}/{p3['crt_auc_lsb']:.4f}, "
            f"trop(S3) 0/12800 pruned, rho {p3['rho_ols']['slope']:.4f} vs s3_ic {p3['s3_ic_ols']['slope']:.4f} (28/28 losses, {p3['s3_ic_over_rho_18b_ops']:.2f}x at 18b); "
            f"Lean 4 {thm_count} theorems (0 sorry); elapsed={d['elapsed_s']:.3f}s"
        ),
    }))


if __name__ == "__main__":
    main()
