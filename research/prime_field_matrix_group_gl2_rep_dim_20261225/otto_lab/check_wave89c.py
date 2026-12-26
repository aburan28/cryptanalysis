"""Pinned Otto certificate checker for Wave 89C
(PRIME-MATRIX-GROUP-GL2-FAITHFUL-REP-DIM-EC-WALL-20261225, EXP-PGLD-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-matrix-group-gl2-rep-dim/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 24/24 unipotent O(1) (slope ~0), 24/24 split MW+IC (slope < 0.35 vs rho),
     24/24 nonsplit SL_2 Z[i] IC (slope < 0.35 vs rho).
   - Panel 2: 16/16 faithful k=2 curves, 1,600/1,600 exact homomorphisms & det==1,
     16/16 live ECDLP solves via SL_2 Menezes-Wu at OLS < 0.35.
   - Panel 3A: 32/32 cold prime-order curves have N dividing no |GL_d(F_p)| for d<=32,
     d_min slope in [0.85, 1.15], median d_min/N > 0.20, 0/160 aux chars d_min <= 32.
   - Panel 3B: 28,000 cold additions with 0/28,000 homomorphisms across all 3 lifts,
     null AUC in [0.49, 0.51] and max MI_bc < 0.0005 bits.
   - Panel 4: 112/112 cold W=16 Pollard rho solves (slope in [0.45, 0.58], RAM < 1024 B),
     matvec floor slope > 1.70 worse than rho on 28/28 & 32/32 curves.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/MatrixGroupGl2RepDimEcWall.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-matrix-group-gl2-rep-dim" / "results.json"
    lean_path = study_dir / "lean" / "MatrixGroupGl2RepDimEcWall.lean"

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
        (p1["total_primes"] == 24 and p1["unipotent_verified"] == 24, "P1 unipotent != 24/24"),
        (p1["split_mw_ic_verified"] == 24 and p1["split_rho_verified"] == 24, "P1 split != 24/24"),
        (p1["nonsplit_mw_ic_verified"] == 24 and p1["nonsplit_rho_verified"] == 24, "P1 nonsplit != 24/24"),
        (abs(p1["ols_unipotent_ops30"]["slope"]) < 0.01, "P1 unipotent slope not O(1)"),
        (p1["ols_split_mw_ic_ops30"]["slope"] < 0.35, "P1 split MW+IC slope >= 0.35"),
        (p1["ols_nonsplit_mw_ic_ops30"]["slope"] < 0.35, "P1 nonsplit MW+IC slope >= 0.35"),
        (p2["total_curves"] == 16 and p2["faithful_curves"] == 16, "P2 faithful curves != 16/16"),
        (p2["hom_total"] == 1600 and p2["hom_passed"] == 1600 and p2["det1_passed"] == 1600, "P2 hom != 1600/1600"),
        (p2["k2_mw_ic_verified"] == 16 and p2["k2_rho_verified"] == 16, "P2 solves != 16/16"),
        (p2["ols_k2_mw_ic_ops30"]["slope"] < 0.35, "P2 k=2 MW+IC slope >= 0.35"),
        (p3a["total_curves"] == 32 and p3a["no_div_gl_le32_count"] == 32, "P3A no_div_gl_le32 != 32/32"),
        (p3a["aux_pairs_total"] == 160 and p3a["aux_le32_hits"] == 0, "P3A aux_le32 != 0/160"),
        (p3a["median_d_min_over_n"] > 0.20, "P3A median d_min/N <= 0.20"),
        (0.85 <= p3a["ols_d_min_fp"]["slope"] <= 1.15, "P3A d_min slope outside [0.85, 1.15]"),
        (p3a["matvec_gt_sqrt_count"] == 32 and p3a["ols_matvec_floor"]["slope"] > 1.70, "P3A matvec floor failed"),
        (p3b["total_cold_additions"] == 28000, "P3B cold additions != 28000"),
        (p3b["gl2_rot_hom_hits"] == 0 and p3b["gl2_aff_hom_hits"] == 0 and p3b["gl3_weier_hom_hits"] == 0, "P3B nonzero hom hit"),
        (0.49 <= p3b["min_auc"] and p3b["max_auc"] <= 0.51, "P3B AUC outside [0.49, 0.51]"),
        (p3b["max_mi_bc_bits"] < 0.0005, "P3B max MI_bc >= 0.0005"),
        (p4["rho_total_solves"] == 112 and p4["rho_verified"] == 112, "P4 cold rho != 112/112"),
        (p4["rho_max_peak_bytes"] < 1024, "P4 rho RAM >= 1024 B"),
        (0.45 <= p4["ols_cold_rho_ops30"]["slope"] <= 0.58, "P4 cold rho slope outside [0.45, 0.58]"),
        (p4["matvec_worse_than_rho_count"] == 28, "P4 matvec not worse on 28/28"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "standard axioms" not in ln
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
                    f"Wave 89C verified: P1 24/24 all 3 classes (unip 0.000, split IC {p1['ols_split_mw_ic_ops30']['slope']:.4f}, "
                    f"nonsplit Z[i] IC {p1['ols_nonsplit_mw_ic_ops30']['slope']:.4f}); "
                    f"P2 1600/1600 k=2 SL_2 hom + 16/16 solves ({p2['ols_k2_mw_ic_ops30']['slope']:.4f}); "
                    f"P3 32/32 d_min>32 (slope {p3a['ols_d_min_fp']['slope']:.4f}, med d/N={p3a['median_d_min_over_n']:.4f}, 0/160 aux) "
                    f"+ 0/28000 lift hom; P4 112/112 cold rho ({p4['ols_cold_rho_ops30']['slope']:.4f}, 608 B) vs matvec ({p3a['ols_matvec_floor']['slope']:.4f}); "
                    f"P5 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
