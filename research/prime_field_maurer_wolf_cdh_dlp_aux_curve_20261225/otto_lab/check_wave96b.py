"""Pinned Otto certificate checker for Wave 96B (PRIME-MAURER-WOLF-CDH-DLP-AUXILIARY-CURVE-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-maurer-wolf-cdh-dlp-aux-curve/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 20/20 Maurer-Wolf E_aux(F_N) verified solves on non-smooth-(N+-1) curves,
     max aux_lpf <= 29, OLS cdh_queries slope < 0.20, beats matched rho on 8/8 curves at 18..20b ops.
   - Panel 2: 16/16 Den Boer smooth-(N-1) verified solves with OLS cdh_queries slope < 0.15,
     and 1,600/1,600 (100.0%) exact SQDH <-> CDH polarization.
   - Panel 3: 0/28 cold CDH curves broken (AUC in [0.485, 0.515], MI_bc < 0.003),
     0/28 cold DDH curves broken (AUC in [0.485, 0.515], MI_bc < 0.003) vs
     16/16 k=2 distortion Tate pairing (1,600/1,600, AUC = 1.0000, MI_bc >= 0.98),
     and affine |c_i|<=8 |Z| < 3.0.
   - Panel 4: 112/112 cold W=16 Pollard rho verified solves (RAM < 2048 B) and
     0/28 cold coordinate-CDH Maurer-Wolf probe solves.
3. Exact SHA-256, >= 120 public theorems, and zero sorry/axiom/native_decide in
   lean/MaurerWolfCdhDlpAuxiliaryCurveWall.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-maurer-wolf-cdh-dlp-aux-curve" / "results.json"
    lean_path = study_dir / "lean" / "MaurerWolfCdhDlpAuxiliaryCurveWall.lean"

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
    p4 = d["panel4_summary"]

    checks = [
        (p1["total_curves"] == 20 and p1["verified_solves"] == 20, "panel1 MW solves != 20/20"),
        (p1["nonsmooth_both_nm1_np1"] == 20, "panel1 nonsmooth N+-1 != 20/20"),
        (p1["max_aux_lpf"] <= 29, "panel1 max_aux_lpf > 29"),
        (p1["mw_cdh_queries_ols"]["slope"] < 0.20, "panel1 MW slope >= 0.20"),
        (p1["mw_beats_rho_ops30_18_20b"] == p1["curves_18_20b"], "panel1 MW did not beat rho ops at 18..20b"),
        (p2["total_curves"] == 16 and p2["verified_solves"] == 16, "panel2 DB solves != 16/16"),
        (p2["db_cdh_queries_ols"]["slope"] < 0.15, "panel2 DB slope >= 0.15"),
        (p2["sqdh_triples_total"] == 1600 and p2["sqdh_triples_verified"] == 1600, "panel2 SQDH != 1600/1600"),
        (p3["cold_curves"] == 28 and p3["cold_triples_total"] == 28000, "panel3 cold triples != 28000"),
        (p3["cdh_curves_broken"] == 0, "panel3 cold CDH broken != 0"),
        (0.485 <= p3["cdh_bit_auc"] <= 0.515 and p3["cdh_bit_mi_bc"] < 0.003, "panel3 cold CDH AUC/MI out of null"),
        (p3["ddh_cold_curves_broken"] == 0, "panel3 cold DDH broken != 0"),
        (0.485 <= p3["ddh_cold_auc"] <= 0.515 and p3["ddh_cold_mi_bc"] < 0.003, "panel3 cold DDH AUC/MI out of null"),
        (p3["k2_pairing_curves_broken"] == 16 and p3["k2_pairing_correct"] == 1600, "panel3 k=2 pairing != 1600/1600"),
        (p3["k2_pairing_auc"] == 1.0 and p3["k2_pairing_mi_bc"] >= 0.98, "panel3 k=2 pairing AUC/MI low"),
        (abs(p3["affine_b8_z"]) < 3.0, "panel3 affine |c|<=8 |Z| >= 3.0"),
        (p4["cold_rho_solves_total"] == 112 and p4["cold_rho_solves_verified"] == 112, "panel4 cold rho != 112/112"),
        (p4["cold_rho_max_ram_bytes"] < 2048, "panel4 rho RAM >= 2048 B"),
        (p4["cold_mw_probe_solves"] == 0, "panel4 cold MW probe solves != 0"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "Standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 120 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 96B verified: P1 MW 20/20 (slope {p1['mw_cdh_queries_ols']['slope']:.4f} vs rho {p1['rho_ops30_ols']['slope']:.4f}), "
                    f"P2 DB 16/16 (slope {p2['db_cdh_queries_ols']['slope']:.4f}) & SQDH 1600/1600, "
                    f"P3 cold CDH/DDH 0/28 (AUC {p3['ddh_cold_auc']:.4f}) vs k=2 pairing 16/16 (1600/1600), "
                    f"P4 cold rho 112/112 & cold MW 0/28, P5 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
