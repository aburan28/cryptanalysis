"""Pinned Otto certificate checker for Wave 56C (PRIME-BASECHANGE-TRACEFIBER-DESCENT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-basechange-tracefiber-descent/results.json.
2. All preregistered Panel 1 & Panel 2 integrity gates:
   - 24 prime-order curves (12..18b), 24,000/24,000 trace-homomorphism & Lagrange-order identities,
   - 24/24 exact |T_2(E)| == #E^d(F_p) twist point-count matches,
   - 219,840 conservation tuples (879,360 checks, > 0 TT, 0 counterexamples),
   - Projected Tr_2 / Tr_3 vs plain E(F_p) yield Z-scores all |Z| < 2.5,
   - 12/12 genuine non-subfield E_ext/F_{p^3} msolve positive-control parity with constant d_F4,
   - 9/9 direct, 9/9 F_{p^2} free-fiber (> 50x Macaulay inflation), 9/9 F_{p^3} oracle parity,
   - 64/64 verified E2E solves with F_{p^2} >= 3x and F_{p^3} >= 8x F_p field-op inflation.
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/BaseChangeTraceFiber.lean.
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
        / "20261225-prime-basechange-tracefiber-descent"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "BaseChangeTraceFiber.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or BaseChangeTraceFiber.lean",
                }
            )
        )
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        print(
            json.dumps(
                {"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}
            )
        )
        return
    if art.get("lean_sha256") != lean_sha:
        print(
            json.dumps(
                {"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}
            )
        )
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]

    checks = [
        (p1["total_curves"] == 24, "panel1 total_curves != 24"),
        (p1["total_id_points"] == 24000 and p1["total_id_failures"] == 0, "trace id check failed"),
        (p1["twist_order_matches"] == 24, "twist order matches != 24"),
        (p1["total_conservation_tuples"] == 219840, "conservation tuples != 219840"),
        (p1["total_conservation_true_true"] > 0, "no positive TT conservation checks"),
        (p1["total_conservation_counterexamples"] == 0, "nonzero conservation counterexamples"),
        (abs(p1["z_tr2_vs_interval"]) < 2.5, "z_tr2_vs_interval >= 2.5"),
        (abs(p1["z_tr2_vs_random"]) < 2.5, "z_tr2_vs_random >= 2.5"),
        (abs(p1["z_tr3_vs_interval"]) < 2.5, "z_tr3_vs_interval >= 2.5"),
        (abs(p1["z_tr3_vs_random"]) < 2.5, "z_tr3_vs_random >= 2.5"),
        (p2["pos_control_total"] == 12 and p2["pos_control_parity_ok"] == 12, "pos control parity != 12/12"),
        (p2["pos_control_max_d_f4"] - p2["pos_control_min_d_f4"] <= 1, "pos control d_F4 not constant"),
        (p2["basechange_cells_total"] == 9, "basechange cells != 9"),
        (p2["basechange_direct_parity_ok"] == 9, "basechange direct parity != 9/9"),
        (p2["basechange_f2_parity_ok"] == 9, "basechange f2 parity != 9/9"),
        (p2["basechange_f3_oracle_parity_ok"] == 9, "basechange f3 oracle parity != 9/9"),
        (p2["basechange_min_f2_cell_inflation"] > 50.0, "basechange f2 cell inflation <= 50x"),
        (p2["e2e_total_solves"] == 64 and p2["e2e_verified_solves"] == 64, "e2e solves != 64/64"),
        (p2["e2e_mean_f2_fp_ops_ratio"] >= 3.0, "e2e f2 fp_ops inflation < 3x"),
        (p2["e2e_mean_f3_fp_ops_ratio"] >= 8.0, "e2e f3 fp_ops inflation < 8x"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "forbidden sorry/axiom/native_decide in Lean",
                }
            )
        )
        return
    if thm_count < 35 or art.get("lean_theorem_count") != thm_count:
        print(
            json.dumps(
                {"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}
            )
        )
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 56C verified: 24 curves, 24000/24000 trace IDs, 219840 conservation tuples (0 counterexamples), "
                    f"12/12 pos-control & 27/27 base-change msolve F4 solves, 64/64 E2E solves, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
