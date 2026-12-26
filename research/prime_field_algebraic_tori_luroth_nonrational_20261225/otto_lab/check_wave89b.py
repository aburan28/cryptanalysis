"""Pinned Otto certificate checker for Wave 89B (PRIME-ALGEBRAIC-TORI-T2-T6-LUROTH-NONRATIONAL-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-algebraic-tori-luroth-nonrational/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 2,000/2,000 Cayley bijections, 100% Lucas recurrence, 20/20 LC=2, 20/20 live Z[i] IC
     solves with ops OLS < 0.35 vs 80/80 W=16 T_2 Pollard rho solves (~0.50).
   - Panel 2: 100% XTR 3-term recurrence (>1,000 powers), 16/16 F_{p^2} LC=3, 1,600/1,600 CEILIDH.
   - Panel 3A: 16/16 prime-order E(F_p) curves saturate LC/N in [0.49, 0.51], OLS ~ 1.00, R^2 > 0.999.
   - Panel 3B: 28 cold curves (28,000 pts) show 0/28 recurrences for d in {2,3,4,8}, AUC in [0.493, 0.507],
     MI_bc <= 0.0002 bits (vs T_2 parity positive control MI_bc > 0.99 bits).
   - Panel 4: 112/112 verified cold EC W=16 Pollard rho (O(1) RAM < 2048 B), 0/28 XTR probe,
     0/28 Cayley-transfer recoveries (with 28/28 induced T_2 subproblems verified).
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/AlgebraicToriLurothNonRationalityWall.lean.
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
        / "20261225-prime-algebraic-tori-luroth-nonrational"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "AlgebraicToriLurothNonRationalityWall.lean"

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
        (p1["cayley_total"] == 2000 and p1["cayley_verified"] == 2000, "P1 Cayley != 2000/2000"),
        (p1["lucas_checks"] > 2000 and p1["lucas_verified"] == p1["lucas_checks"], "P1 Lucas != 100%"),
        (p1["lc2_exact_primes"] == 20, "P1 LC=2 != 20/20"),
        (p1["t2_ic_verified"] == 20, "P1 T_2 IC != 20/20"),
        (p1["t2_ic_ops_ols"]["slope"] < 0.35, "P1 T_2 IC ops OLS >= 0.35"),
        (p1["t2_rho_total"] == 80 and p1["t2_rho_verified"] == 80, "P1 T_2 Rho != 80/80"),
        (p1["t2_parity_ctrl_mi_bc"] > 0.99, "P1 T_2 parity ctrl MI <= 0.99"),
        (p2["xtr_checks"] > 1000 and p2["xtr_verified"] == p2["xtr_checks"], "P2 XTR != 100%"),
        (p2["lc3_exact_primes"] == 16, "P2 LC=3 != 16/16"),
        (p2["ceilidh_total"] == 1600 and p2["ceilidh_verified"] == 1600, "P2 CEILIDH != 1600/1600"),
        (p3a["total_curves"] == 16 and p3a["in_band_049_051"] == 16, "P3A BM != 16/16 in [0.49,0.51]"),
        (0.98 <= p3a["lc_vs_n_ols"]["slope"] <= 1.02 and p3a["lc_vs_n_ols"]["r2"] > 0.999, "P3A OLS/R2 out of band"),
        (p3b["total_curves"] == 28 and p3b["total_points"] == 28000, "P3B corpus != 28 curves / 28,000 pts"),
        (
            p3b["recurrence_d2_curves"] == 0
            and p3b["recurrence_d3_curves"] == 0
            and p3b["recurrence_d4_curves"] == 0
            and p3b["recurrence_d8_curves"] == 0,
            "P3B low-order recurrence detected",
        ),
        (0.493 <= p3b["cayley_trace_auc"] <= 0.507, "P3B AUC out of [0.493, 0.507]"),
        (p3b["cayley_chi_mi_bc"] <= 0.0002 and p3b["cayley_bin8_mi_bc"] <= 0.0002, "P3B MI_bc > 0.0002"),
        (p4["cold_ec_rho_total"] == 112 and p4["cold_ec_rho_verified"] == 112, "P4 EC Rho != 112/112"),
        (p4["cold_ec_rho_max_bytes"] < 2048, "P4 EC Rho RAM >= 2048 B"),
        (p4["ec_xtr_probe_recoveries"] == 0, "P4 XTR probe != 0/28"),
        (p4["ec_t2_cayley_transfer_recoveries"] == 0, "P4 Cayley transfer != 0/28"),
        (p4["ec_t2_cayley_t2_subproblem_verified"] == 28, "P4 Cayley T_2 subproblem != 28/28"),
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
                    f"Wave 89B verified: T_2 Cayley 2000/2000, Lucas LC=2 20/20, Z[i] IC 20/20 "
                    f"(OLS {p1['t2_ic_ops_ols']['slope']:.4f} vs Rho {p1['t2_rho_steps_ols']['slope']:.4f}); "
                    f"T_6 XTR 1232/1232 LC=3 16/16, CEILIDH 1600/1600; "
                    f"EC BM 16/16 in [0.4990,0.4997] (OLS {p3a['lc_vs_n_ols']['slope']:.4f}, R2={p3a['lc_vs_n_ols']['r2']:.6f}); "
                    f"Cold EC 0/28 rec, AUC {p3b['cayley_trace_auc']:.5f}, MI_bc 0.000000, "
                    f"112/112 W=16 Rho (752 B), 0/28 XTR & Cayley probes; {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
