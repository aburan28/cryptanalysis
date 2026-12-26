"""Pinned Otto certificate checker for Wave 80B (PRIME-HARDCORE-BIT-GOLDREICH-LEVIN-REDUCTION-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-hardcore-bit-goldreich-levin/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 384/384 LSB halving, 384/384 MSB binary search, 96/96 matched W=16 Pollard rho
     (0 restarts, alpha_rho in [0.45, 0.60]), max_alpha_lsb < 0.12, p_err <= 0.25 alpha_msb < 0.12,
     and 22b speedups >= 5x at 75% accuracy (>= 70x at 100%).
   - Panel 2: 288/288 Goldreich-Levin m=8 (256-point) FWHT list-decoding recoveries verified
     (288/288 rank-1 hits), max_alpha_gl < 0.15.
   - Panel 3: 32 curves, 38,400 audit targets, 36 cells with AUC in [0.49, 0.51],
     max_mi_bc_bits <= 0.0002, max |Z_phi| < 3.197 (Bonferroni 0.05); live 64-target plug-in
     recovers 0/64 cold across LSB/MSB/GL vs 64/64 genuine eps=0.20 controls and 64/64 matched
     W=16 <-1>-rho (0 restarts, alpha_rho in [0.42, 0.58]).
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/HardcoreBitGoldreichLevin.lean.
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
        / "20261225-prime-hardcore-bit-goldreich-levin"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "HardcoreBitGoldreichLevin.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or HardcoreBitGoldreichLevin.lean",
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
    p1 = d["panel1_summary"]
    p1n = d["panel1_noise_summaries"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (p1["total_curves"] == 24 and p1["lsb_total"] == 384 and p1["lsb_verified"] == 384, "panel1 LSB != 384/384"),
        (p1["msb_total"] == 384 and p1["msb_verified"] == 384, "panel1 MSB != 384/384"),
        (p1["rho_total"] == 96 and p1["rho_verified"] == 96 and p1["rho_restarts"] == 0, "panel1 rho != 96/96 (0 restarts)"),
        (0.45 <= p1["ols_rho"]["slope"] <= 0.60, "panel1 rho slope out of range"),
        (p1["max_alpha_lsb"] < 0.12, "panel1 max_alpha_lsb >= 0.12"),
        (p1n[0]["ols_msb"]["slope"] < 0.12 and p1n[1]["ols_msb"]["slope"] < 0.12 and p1n[2]["ols_msb"]["slope"] < 0.12, "panel1 msb slope >= 0.12 for p_err<=0.25"),
        (p1["speedup_22b_lsb_p25"] >= 5.0 and p1["speedup_22b_msb_p25"] >= 5.0, "panel1 22b 75% speedup < 5x"),
        (p1["speedup_22b_lsb_p0"] >= 70.0 and p1["speedup_22b_msb_p0"] >= 70.0, "panel1 22b exact speedup < 70x"),
        (p2["gl_m"] == 8 and p2["gl_points"] == 256 and p2["gl_total"] == 288 and p2["gl_verified"] == 288, "panel2 GL != 288/288"),
        (p2["gl_rank1_hits"] == 288 and p2["max_alpha_gl"] < 0.15, "panel2 GL rank1 or alpha_gl failed"),
        (p3["total_curves"] == 32 and p3["total_audit_targets"] == 38400 and p3["num_cells"] == 36, "panel3 audit dimensions mismatch"),
        (0.49 <= p3["min_auc"] and p3["max_auc"] <= 0.51, "panel3 AUC outside [0.49, 0.51]"),
        (p3["max_mi_bc_bits"] <= 0.0002, "panel3 max MI_bc > 0.0002"),
        (p3["max_abs_z_phi"] < 3.197, "panel3 max |Z_phi| >= Bonferroni 3.197"),
        (p3["plugin_total"] == 64 and p3["cold_plugin_lsb_recovered"] == 0 and p3["cold_plugin_msb_recovered"] == 0 and p3["cold_plugin_gl_recovered"] == 0, "panel3 cold plug-in != 0/64"),
        (p3["ctrl_eps20_lsb_recovered"] == 64 and p3["ctrl_eps20_msb_recovered"] == 64 and p3["ctrl_eps20_gl_recovered"] == 64, "panel3 eps=0.20 control != 64/64"),
        (p3["plugin_rho_recovered"] == 64 and p3["plugin_rho_restarts"] == 0 and 0.42 <= p3["ols_plugin_rho"]["slope"] <= 0.58, "panel3 matched rho failed"),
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
        and "zero `sorry`" not in ln
        and "0 sorry" not in ln
        and "0-sorry" not in ln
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
                    f"Wave 80B verified: P1 384/384 LSB (max_a={p1['max_alpha_lsb']:.4f}, 22b {p1['speedup_22b_lsb_p25']:.2f}x@75%/{p1['speedup_22b_lsb_p0']:.1f}x@100%) "
                    f"& 384/384 MSB (22b {p1['speedup_22b_msb_p25']:.2f}x@75%/{p1['speedup_22b_msb_p0']:.1f}x@100%) vs 96/96 W=16 rho (0 restarts, a={p1['ols_rho']['slope']:.4f}); "
                    f"P2 288/288 GL m=8 FWHT (288/288 rank-1, a={p2['max_alpha_gl']:.4f}); "
                    f"P3 36 cells over 38,400 targets AUC=[{p3['min_auc']:.4f},{p3['max_auc']:.4f}] max|Z_phi|={p3['max_abs_z_phi']:.3f} maxMI_bc={p3['max_mi_bc_bits']:.6f}, "
                    f"live plug-in 0/64 cold vs 64/64 eps=0.20 & 64/64 rho (a={p3['ols_plugin_rho']['slope']:.4f}); {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
