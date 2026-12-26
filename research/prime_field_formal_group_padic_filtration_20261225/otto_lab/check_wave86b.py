"""Pinned Otto certificate checker for Wave 86B (PRIME-FORMAL-GROUP-P-ADIC-FILTRATION-HENSEL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-formal-group-padic-filtration/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - 2,400/2,400 exact formal-log additivity, formal-group law parity, and isomorphism match mod p^4.
   - 24/24 anomalous Smart recoveries (12..26b, OLS ops30 < 0.10), 240/240 lift invariance,
     24/24 matched W=16 rho verified, 24..26b speedup > 50x.
   - 28/28 planted zero-offset ordinary recoveries (12..18b, OLS ops30 < 0.10), control AUC == 1.0.
   - 0/28 cold ordinary recoveries at p^2, p^3, p^4; 560/560 exact affine shift bijection (28/28 distinct);
     28,000 cold targets AUC in [0.493, 0.507] and MI_bc <= 0.0002 bits.
   - 112/112 cold rho & 112/112 lifted rho verified, min ops overhead > 4.0x on 28/28 curves.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/FormalGroupPadicFiltrationWall.lean.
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
        / "20261225-prime-formal-group-padic-filtration"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "FormalGroupPadicFiltrationWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or FormalGroupPadicFiltrationWall.lean"}))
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
        (p1["total_anomalous_curves"] == 24 and p1["smart_verified"] == 24, "panel1 anomalous smart != 24/24"),
        (p1["total_kernel_pairs"] == 2400 and p1["formal_log_additive_ok"] == 2400, "panel1 formal log additivity != 2400/2400"),
        (p1["formal_group_law_ok"] == 2400 and p1["iso_log_match_ok"] == 2400, "panel1 formal group law parity != 2400/2400"),
        (p1["lifts_total"] == 240 and p1["lifts_invariant"] == 240, "panel1 lift invariance != 240/240"),
        (p1["rho_verified"] == 24, "panel1 matched rho != 24/24"),
        (p1["smart_ops30_ols"]["slope"] < 0.10, "panel1 smart slope >= 0.10"),
        (p1["mean_speedup_24_26b"] > 50.0, "panel1 24..26b speedup <= 50x"),
        (p1["control_auc"] == 1.0, "panel1 control_auc != 1.0"),
        (p2["total_ordinary_curves"] == 28 and p2["zero_offset_verified"] == 28, "panel2 zero_offset != 28/28"),
        (p2["zero_offset_ops30_ols"]["slope"] < 0.10, "panel2 zero_offset slope >= 0.10"),
        (p2["control_auc"] == 1.0, "panel2 control_auc != 1.0"),
        (p3["cold_rec_p2"] == 0 and p3["cold_rec_p3"] == 0 and p3["cold_rec_p4"] == 0, "panel3 cold recovery != 0/0/0"),
        (p3["affine_shifts_total"] == 560 and p3["affine_shifts_exact"] == 560, "panel3 affine shifts != 560/560"),
        (p3["affine_curves_all_distinct"] == 28, "panel3 affine distinct curves != 28/28"),
        (p3["cold_targets_total"] == 28000, "panel3 cold_targets_total != 28000"),
        (0.493 <= p3["cold_auc_p2"] <= 0.507, "panel3 cold_auc_p2 outside [0.493, 0.507]"),
        (p3["cold_mi_bc_p2"] <= 0.0002, "panel3 cold_mi_bc_p2 > 0.0002"),
        (p4["cold_rho_verified"] == 112 and p4["lifted_rho_verified"] == 112, "panel4 rho verified != 112/112"),
        (p4["lifted_overhead_gt4_curves"] == 28 and p4["min_ops_overhead"] > 4.0, "panel4 lifted overhead <= 4x"),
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
        and "#print axioms" not in ln
        and "0 sorry" not in ln
        and "standard axioms" not in ln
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
                    f"Wave 86B verified: 24/24 anomalous (2400/2400 log add, 240/240 lifts, slope {p1['smart_ops30_ols']['slope']:.4f}, "
                    f"24-26b {p1['mean_speedup_24_26b']:.1f}x), 28/28 zero-offset (slope {p2['zero_offset_ops30_ols']['slope']:.4f}), "
                    f"0/28 cold p^2..p^4 (560/560 affine, 28k AUC {p3['cold_auc_p2']:.5f}, MI_bc {p3['cold_mi_bc_p2']:.6f}), "
                    f"112/112 cold+lifted rho ({p4['mean_ops_overhead']:.2f}x overhead), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
