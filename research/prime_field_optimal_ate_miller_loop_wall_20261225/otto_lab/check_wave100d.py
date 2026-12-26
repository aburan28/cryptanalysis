"""Pinned Otto certificate checker for Wave 100D
(PRIME-ELLIPTIC-CURVE-PAIRING-OPTIMAL-ATE-MILLER-LOOP-WALL-20261225, EXP-PATE-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-optimal-ate-miller-loop/results.json.
2. All preregistered Panel 1, 2, 3A, 3B, and 4 gates:
   - Panel 1 (Control A): 16 k=2 curves (1,600/1,600 bilinearity, 16/16 T_2 IC solves,
     grp+LA OLS < 0.32 << 0.50); 12 k=3 MNT curves (600/600 bilinearity, 600/600 Ate=Tate
     consistency, 12/12 shortened Ate loops).
   - Panel 2 (Control B): 1,600/1,600 k=2 pairing DDH (800 TP / 800 TN, OLS <= 0.16),
     600/600 k=3 shortened Ate co-DDH.
   - Panel 3A (Cold Trivial Codomain & Huge k): 28/28 coprime to p^d - 1 (d <= 12),
     min ord_N(p) > 12, median ord/N >= 0.25, 28,000/28,000 Fermat & N-th powers,
     raw bilinearity fail > 99.9% for both f_N and f_{t-1}.
   - Panel 3B (Cold Raw Miller Independence): 0/28 leaked, mean AUC in [0.48, 0.52],
     mean MI_bc < 0.015 bits, max |Z| < 3.5, cold DDH acc in [0.46, 0.54], 0 breaks, 0 solves.
   - Panel 4 (E2E Cold): 112/112 verified W=16 negation Pollard rho solves (OLS in [0.42, 0.58],
     O(1) RAM) vs F_{p^k} single-element bit-width OLS in [0.85, 1.15] (> 100x rho at 18b).
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/OptimalAteMillerLoopEcWall.lean.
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
        / "20261225-prime-optimal-ate-miller-loop"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "OptimalAteMillerLoopEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or OptimalAteMillerLoopEcWall.lean",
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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["k2_curves"] == 16 and p1["k2_bilin_pass"] == 1600, "panel1 k2 bilin != 1600/1600"),
        (p1["k2_ic_solved"] == 16 and p1["k2_rho_solved"] == 16, "panel1 k2 solves != 16/16"),
        (p1["k2_ic_grp_la_ols"] < 0.32, "panel1 k2 IC OLS >= 0.32"),
        (p1["k3_curves"] == 12 and p1["k3_bilin_pass"] == 600, "panel1 k3 bilin != 600/600"),
        (p1["k3_ate_tate_pass"] == 600 and p1["k3_shortened_count"] == 12, "panel1 k3 Ate consistency/shortening failed"),
        (p2["k2_ddh_correct"] == 1600 and p2["k2_ddh_fp"] == 0 and p2["k2_ddh_fn"] == 0, "panel2 k2 DDH != 1600/1600"),
        (0.02 <= p2["k2_ddh_ops_ols_log2p"] <= 0.16, "panel2 k2 DDH OLS out of [0.02, 0.16]"),
        (p2["k3_ddh_correct"] == 600 and p2["k3_ddh_total"] == 600, "panel2 k3 co-DDH != 600/600"),
        (p3a["cold_curves"] == 28 and p3a["coprime_all_d_curves"] == 28, "panel3a coprime != 28/28"),
        (p3a["min_ord_n_p"] > 12 and p3a["median_ord_ratio"] >= 0.25, "panel3a ord_N(p) too small"),
        (p3a["fermat_pass"] == 28000 and p3a["nth_power_pass"] == 28000, "panel3a N-th power != 28000/28000"),
        (p3a["raw_fn_fail_rate"] > 0.999 and p3a["raw_ft_fail_rate"] > 0.999, "panel3a raw fail <= 99.9%"),
        (p3b["curves_leaked"] == 0 and p3b["cold_ddh_breaks"] == 0 and p3b["cold_raw_solves"] == 0, "panel3b unexpected leak/solve"),
        (0.48 <= p3b["mean_auc_fn"] <= 0.52 and 0.48 <= p3b["mean_auc_ft"] <= 0.52, "panel3b AUC out of [0.48, 0.52]"),
        (p3b["mean_mi_bc_fn"] < 0.015 and p3b["mean_mi_bc_ft"] < 0.015, "panel3b MI_bc >= 0.015"),
        (p3b["max_abs_z"] < 3.5 and 0.46 <= p3b["cold_ddh_mean_acc"] <= 0.54, "panel3b Z or DDH out of null range"),
        (p4["rho_solved"] == 112 and p4["rho_total"] == 112, "panel4 rho != 112/112"),
        (0.42 <= p4["rho_ops_ols_slope"] <= 0.58, "panel4 rho OLS out of [0.42, 0.58]"),
        (0.85 <= p4["fpk_bits_ols_slope"] <= 1.15 and p4["fpk_over_rho_18b"] > 100.0, "panel4 F_{p^k} wall failed"),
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
                {"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}
            )
        )
        return
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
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
                    f"Wave 100D verified: P1 k=2 bilin 1600/1600 & T2 IC 16/16 (OLS={p1['k2_ic_grp_la_ols']:.4f}), "
                    f"k=3 MNT Ate=Tate 600/600 (12/12 shortened, {p1['k3_mean_miller_op_ratio']:.2f}x ops), "
                    f"P2 DDH 1600/1600 (OLS={p2['k2_ddh_ops_ols_log2p']:.4f}) & k=3 600/600, "
                    f"P3A/B 28/28 coprime (med k/N={p3a['median_ord_ratio']:.4f}), 28k/28k N-th powers, 0/28 leaks, "
                    f"P4 112/112 W=16 rho (OLS={p4['rho_ops_ols_slope']:.4f}) vs F_p^k ({p4['fpk_over_rho_18b']:.0f}x at 18b), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
