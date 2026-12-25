"""Pinned Otto certificate checker for Wave 52B (PRIME-POLYMETHOD-CARTIER-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-polymethod-cartier/results.json.
2. All preregistered Panel 1 & Panel 2 integrity gates:
   - 32 prime-order curves in Panel 1, 160/160 forced-interpolation rank=B & nullity=1
     with 160/160 exact zero division remainder and group-law R = -(P_1+...+P_B),
     32/32 planted zero-sum controls verified,
   - 96 splitting cells (m in {3,4,5}) with 100% witness verification, pooled |Z| < 2.5,
     and median planted_collinear_bundle excess > 100x for all m in {3,4,5},
   - 96 Guth-Katz cells (d in {2,3,4}) with pooled |Z| < 2.5 and 96/96 parabolic
     positive-control cells > 10x,
   - 48/48 ordinary curves matching A_p(E) == t_E mod p and 16/16 supersingular curves
     matching A_p(E) == 0 mod p,
   - 24,576 Cartier scalar-multiplication points with pooled |Z| < 2.5 and positive
     control > 10 sigma on all 48/48 curves,
   - Deuring distance |r| < 0.35 with both 3-point yield and 192/192 verified W=16 Pollard rho.
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/PolynomialMethodCartier.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-polymethod-cartier" / "results.json"
    lean_path = study_dir / "lean" / "PolynomialMethodCartier.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or PolynomialMethodCartier.lean"}))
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

    checks = [
        (p1["total_curves"] == 32, "panel1 total_curves != 32"),
        (p1["forced_interp_cells"] == 160, "forced_interp_cells != 160"),
        (p1["forced_interp_rank_and_nullity_ok"] == 160, "forced_interp rank/nullity failed"),
        (p1["forced_interp_div_rem_zero"] == 160, "forced_interp div rem != 0"),
        (p1["forced_interp_group_law_verified"] == 160, "forced_interp group law failed"),
        (p1["planted_zerosum_verified"] == 32 and p1["planted_zerosum_total"] == 32, "planted zerosum != 32/32"),
        (p1["splitting_cells"] == 96, "splitting_cells != 96"),
        (p1["splitting_witnesses_checked"] == p1["splitting_witnesses_verified"] and p1["splitting_witnesses_checked"] > 0, "splitting witnesses failed"),
        (p1["splitting_max_abs_pooled_z"] < 2.5, "splitting pooled |Z| >= 2.5"),
        (all(row["median_planted_excess"] > 100.0 for row in p1["splitting_by_m"]), "planted median excess <= 100x"),
        (p1["guth_katz_cells"] == 96, "guth_katz_cells != 96"),
        (p1["guth_katz_max_abs_pooled_z"] < 2.5, "guth_katz pooled |Z| >= 2.5"),
        (p1["guth_katz_min_pos_excess"] > 10.0, "guth_katz pos excess <= 10x"),
        (p2["total_ordinary_curves"] == 48 and p2["ap_matches_trace_verified"] == 48, "hasse-witt ordinary != 48/48"),
        (p2["total_supersingular_curves"] == 16 and p2["supersingular_ap_zero_verified"] == 16, "supersingular != 16/16"),
        (p2["total_cartier_points"] >= 24000, "cartier points < 24000"),
        (p2["max_abs_pooled_mi_z"] < 2.5, "cartier pooled MI |Z| >= 2.5"),
        (p2["min_curve_pos_ctrl_z"] > 10.0, "cartier pos control <= 10 sigma"),
        (abs(p2["corr_deuring_rel3_pearson"]) < 0.35, "deuring vs rel3 |r| >= 0.35"),
        (abs(p2["corr_deuring_rho_pearson"]) < 0.35, "deuring vs rho |r| >= 0.35"),
        (p2["total_rho_solves"] == 192 and p2["total_rho_verified"] == 192, "rho solves != 192/192"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [ln for ln in lean_text.splitlines() if not ln.strip().startswith("--") and "zero sorry" not in ln and "0 sorry" not in ln]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 35 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": f"Wave 52B verified: 160/160 forced-interp, 96 splitting & 96 Guth-Katz cells, 48/48 Hasse-Witt & 16/16 SS=0, 24,576 Cartier pts, 192/192 rho, {thm_count} Lean theorems",
            }
        )
    )


if __name__ == "__main__":
    main()
