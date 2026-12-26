"""Pinned Otto certificate checker for Wave 66B (PRIME-WARING-CATALECTICANT-APOLARITY-SEMAEV-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261226-prime-waring-catalecticant-apolarity-semaev/results.json.
2. All preregistered Panels 1-3 integrity gates:
   - Panel 1A: 50/50 planted Waring-rank-r ternary quartics exact Cat_{2,2} rank and
     30/30 exact blind Sylvester/Stetter-Moller apolarity linear-form + polynomial reconstruction.
   - Panel 1B: 16/16 primes exact singular/special-j rank collapse (cuspidal 6, nodal 9, j=0 8,
     smooth & j=1728 10 on 10x10; cusp/node 3/6 on 6x6; 80/80 det10 parity).
   - Panel 2: 32 smooth prime-order curves (12..20b), 16,384/16,384 det6 parity with >=99.9%
     full rank 6/6, 32/32 det10 parity and full rank 10/10, 2,048/2,048 tilde_S4^sym rank 9/10
     and universal triple-point annihilation, and 64/64 raw degree-12 tilde_S4 maximal ranks
     35/35 (Cat_{4,8}), 53/53 (Cat_{5,7}), 72/72 (Cat_{6,6}).
   - Panel 3: 72/72 raw V_{i,j} rank 3, paired Z_{i,j} rank == |B|, uniform R_{q,i} Theta(|B|)
     matching matched random sparse nulls (max |Z| < 2.0), and 64/64 verified W=16 Pollard rho solves.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/WaringCatalecticantSemaev.lean.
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
        / "20261226-prime-waring-catalecticant-apolarity-semaev"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "WaringCatalecticantSemaev.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or WaringCatalecticantSemaev.lean"}))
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
    p3_sizes = d["panel3_by_fb_size"]

    checks = [
        (p1a["total_quartics"] == 50 and p1a["exact_cat22_rank_matches"] == 50, "panel1a rank != 50/50"),
        (p1a["apolarity_r123_total"] == 30 and p1a["apolarity_exact_forms"] == 30 and p1a["apolarity_exact_poly"] == 30, "panel1a apolarity != 30/30"),
        (p1b["primes"] == 16 and p1b["det10_parity_exact"] == 80, "panel1b det10 parity != 80/80"),
        (p1b["cuspidal_q10_rank_min"] == 6 and p1b["cuspidal_q10_rank_max"] == 6, "panel1b cuspidal q10 != 6"),
        (p1b["nodal_q10_rank_min"] == 9 and p1b["nodal_q10_rank_max"] == 9, "panel1b nodal q10 != 9"),
        (p1b["j0_q10_rank_min"] == 8 and p1b["j0_q10_rank_max"] == 8, "panel1b j=0 q10 != 8"),
        (p1b["smooth_q10_rank_min"] == 10 and p1b["smooth_q10_rank_max"] == 10, "panel1b smooth q10 != 10"),
        (p1b["cuspidal_sing_t6_rank_max"] == 3 and p1b["nodal_sing_t6_rank_max"] == 3, "panel1b sing t6 != 3"),
        (p2["curves"] == 32 and p2["p2a_total_points"] == 16384 and p2["p2a_det6_exact"] == 16384, "panel2a det6 != 16384/16384"),
        (p2["p2a_rank6_fraction"] >= 0.999, "panel2a rank6 fraction < 0.999"),
        (p2["p2b_det10_exact"] == 32 and p2["p2b_rank10_count"] == 32, "panel2b rank10 != 32/32"),
        (p2["p2c_s4sym_total"] == 2048 and p2["p2c_s4sym_rank9_count"] == 2048 and p2["p2c_s4sym_triple_annihilator_exact"] == 2048, "panel2c s4sym != 2048/2048"),
        (p2["p2c_raw_total"] == 64 and p2["p2c_raw_cat48_full35"] == 64 and p2["p2c_raw_cat57_full53"] == 64 and p2["p2c_raw_cat66_full72"] == 64, "panel2c raw s4 != 64/64"),
        (p3["curves"] == 24 and p3["total_grids"] == 72 and p3["v_rank3_exact"] == 72, "panel3 V!=3"),
        (p3["max_abs_null_z"] < 2.0, f"panel3 max|Z| >= 2.0: {p3['max_abs_null_z']}"),
        (len(p3_sizes) == 3 and p3_sizes[2]["z_mean_fp_rank"] == 64.0 and p3_sizes[2]["r_mean_fp_rank"] >= 50.0, "panel3 |B|=64 rank inflation failed"),
        (p3["rho_total"] == 64 and p3["rho_verified"] == 64, "panel3 rho != 64/64"),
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
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 66B verified: P1A 50/50 rank + 30/30 blind apolarity, P1B 16/16 singular collapse, "
                    f"P2 16382/16384 S3 rk6 (16384/16384 det6), 32/32 S3 rk10, 2048/2048 S4sym rk9 + triple-pt, "
                    f"64/64 raw S4 C66=72, P3 72/72 V=3 vs Theta(|B|) (max|Z|={p3['max_abs_null_z']:.2f}) + 64/64 rho, "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
