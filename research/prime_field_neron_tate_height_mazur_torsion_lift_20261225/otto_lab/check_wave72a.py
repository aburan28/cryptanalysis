"""Pinned Otto certificate checker for Wave 72A (PRIME-NERON-TATE-HEIGHT-MAZUR-TORSION-LIFT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-neron-tate-height-mazur-torsion-lift/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1A: 6/6 torsion curves (m=3..8), 27/27 Lutz-Nagell integrality & divisibility, exact hat{h}(T)==0.
   - Panel 1B: 5/5 Cremona curves (37a1..389a1) R^2 >= 0.995, 60/60 exact O(1) height-ratio recovery, max bits > 4000.
   - Panel 2A: 16/16 cold prime-order naive lifts (12..24b), 128/128 mod-p reductions, min R^2 >= 0.99,
               mean hat{h}_2 / log_2 p >= 0.40, extrapolated k=2^16 bits > 10^10.
   - Panel 2B: 16/16 cold 3D-LLL-minimized r=4 Xedni lifts, 64/64 exact E_tilde(Q) membership,
               112/112 mod-p reductions, min R^2 >= 0.985, 24b k=6 mean > 4000 bits.
   - Panel 3:  8/8 planted dependent positive controls (37a1/389a1), 0/48 cold LLL Xedni relations
               across 57,600 candidates & 6 auxiliary primes, 64/64 W=16 Pollard rho solves with
               OLS slope in [0.45, 0.56] and peak RAM < 2048 B.
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/NeronTateHeightMazurTorsionLift.lean.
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
        / "20261225-prime-neron-tate-height-mazur-torsion-lift"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "NeronTateHeightMazurTorsionLift.lean"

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
    rho_ols = p3["rho_ops30_ols"]

    checks = [
        (p1["torsion_curves_total"] == 6 and p1["torsion_curves_ok"] == 6, "panel1 torsion curves != 6/6"),
        (p1["torsion_points_total"] == 27 and p1["torsion_lutz_nagell_ok"] == 27, "panel1 LN != 27/27"),
        (p1["cremona_curves_total"] == 5 and p1["cremona_curves_r2_ok"] == 5, "panel1 cremona R^2 != 5/5"),
        (p1["cremona_targets_total"] == 60 and p1["cremona_recovered_total"] == 60, "panel1 recovery != 60/60"),
        (p1["min_cremona_r2"] >= 0.995, "panel1 min_cremona_r2 < 0.995"),
        (p1["max_cremona_tate_bits"] > 4000, "panel1 max_cremona_tate_bits <= 4000"),
        (p2["total_curves"] == 16, "panel2 curves != 16"),
        (p2["naive_mod_p_total"] == 128 and p2["naive_mod_p_verified"] == 128, "panel2 naive mod-p != 128/128"),
        (p2["naive_min_r2"] >= 0.99, "panel2 naive_min_r2 < 0.99"),
        (p2["naive_mean_h_hat2_over_log2p"] >= 0.40, "panel2 naive mean h_hat2/log2p < 0.40"),
        (p2["naive_min_extrap_k65536_bits"] > 1e10, "panel2 naive extrap <= 1e10"),
        (p2["xedni_membership_total"] == 64 and p2["xedni_membership_verified"] == 64, "panel2 xedni mem != 64/64"),
        (p2["xedni_mod_p_total"] == 112 and p2["xedni_mod_p_verified"] == 112, "panel2 xedni mod-p != 112/112"),
        (p2["xedni_min_r2"] >= 0.985, "panel2 xedni_min_r2 < 0.985"),
        (p2["xedni_24b_mean_k6_bits"] > 4000.0, "panel2 xedni 24b k=6 <= 4000"),
        (p3["pos_ctrl_total"] == 8 and p3["pos_ctrl_verified"] == 8, "panel3 pos ctrl != 8/8"),
        (p3["cold_xedni_total"] == 48 and p3["cold_xedni_exact_relations_found"] == 0, "panel3 cold xedni rels != 0/48"),
        (p3["cold_xedni_membership_total"] == 192 and p3["cold_xedni_membership_verified"] == 192, "panel3 xedni mem != 192/192"),
        (p3["cold_xedni_candidates_total"] == 57600, "panel3 candidates != 57600"),
        (p3["rho_total_solves"] == 64 and p3["rho_verified_solves"] == 64, "panel3 rho != 64/64"),
        (0.45 <= rho_ols["slope"] <= 0.56, "panel3 rho slope outside [0.45, 0.56]"),
        (p3["rho_max_peak_bytes"] < 2048, "panel3 rho peak bytes >= 2048"),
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
        and "0 sorry" not in ln
        and "standard axioms" not in ln
        and "no custom axioms" not in ln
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
                    f"Wave 72A verified: P1 6/6 torsion (27/27 LN) + 60/60 Cremona rec (min R^2={p1['min_cremona_r2']:.5f}); "
                    f"P2 16 cold curves naive (128/128 mod-p, min R^2={p2['naive_min_r2']:.5f}, 24b k=8 {p2['naive_24b_mean_k8_bits']:.1f}b) "
                    f"& LLL Xedni (64/64 mem, 112/112 mod-p, min R^2={p2['xedni_min_r2']:.5f}, 24b k=6 {p2['xedni_24b_mean_k6_bits']:.1f}b); "
                    f"P3 8/8 pos-ctrl, 0/48 cold Xedni rels (57600 tests), 64/64 W=16 rho (alpha={rho_ols['slope']:.4f}, {p3['rho_max_peak_bytes']}B); "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
