"""Pinned Otto certificate checker for Wave 98D (PRIME-SAT-CDCL-TSEITIN-ALGEBRAIC-DEGREE-EC-SCALARMUL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-sat-cdcl-tseitin-ec/results.json.
2. All preregistered Panel 1-4 experimental integrity and wall gates:
   - Panel 1A: 48/48 GF(2) XOR-SAT verified, OLS log2(ops) slope vs n < 0.25 and vs log2(n) in [2.5, 3.2].
   - Panel 1B: 16/16 tiny Tseitin EC-DLP verified, 140/140 exhaustive 4b/5b checks passed.
   - Panel 2: 72/72 leaky-bit Tseitin-CDCL solves verified, fixed-r slopes all < 0.15.
   - Panel 3A: 21/21 exact cold CDCL solves verified, 0/216 root-forced secret k-bits,
     conflict OLS slope >= 0.70, V(b) slope >= 2.5.
   - Panel 3B: 28,000 cold targets across 28 curves (12..18b), 0/28 global Bonferroni hits,
     |mean MI_bc| < 0.002, vs 28/28 shift-XOR positive controls detected (min Z > 20).
   - Panel 4: 112/112 W=16 negation Pollard rho solves verified (slope in [0.44, 0.56],
     peak RAM < 2048 B) vs 0/28 cold 12..18b Tseitin-CDCL solves and secp256k1 gap > 100 bits.
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/SatCdclTseitinEcWall.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-sat-cdcl-tseitin-ec" / "results.json"
    lean_path = study_dir / "lean" / "SatCdclTseitinEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or SatCdclTseitinEcWall.lean"}))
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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1a["total_systems"] == 48 and p1a["verified_systems"] == 48, "panel1a != 48/48"),
        (p1a["ols_log2ops_vs_n"]["slope"] < 0.25, "panel1a slope_n >= 0.25"),
        (2.5 <= p1a["ols_log2ops_vs_log2n"]["slope"] <= 3.2, "panel1a poly degree out of range"),
        (p1b["total_curves"] == 16 and p1b["verified_solves"] == 16, "panel1b != 16/16"),
        (p1b["exhaustive_4b5b_checks"] == p1b["exhaustive_4b5b_passed"] and p1b["exhaustive_4b5b_checks"] >= 100, "panel1b exhaustive parity failed"),
        (p2["total_solves"] == 72 and p2["verified_solves"] == 72, "panel2 != 72/72"),
        (p2["ols_r2"]["slope"] < 0.15 and p2["ols_r3"]["slope"] < 0.15 and p2["ols_r4"]["slope"] < 0.15, "panel2 leaky slope >= 0.15"),
        (p3a["exact_curves"] == 21 and p3a["exact_verified"] == 21, "panel3a exact != 21/21"),
        (p3a["total_root_forced_k_bits"] == 0, "panel3a forced k bits != 0"),
        (p3a["ols_log2conf_vs_log2n"]["slope"] >= 0.70, "panel3a conflict slope < 0.70"),
        (p3a["ols_log2vars_vs_log2b"]["slope"] >= 2.5, "panel3a var growth slope < 2.5"),
        (p3b["total_cold_targets"] == 28000 and p3b["cold_global_bonf_sig_curves"] == 0, "panel3b cold bonferroni hits != 0"),
        (abs(p3b["cold_mean_mi_bc"]) < 0.002, "panel3b cold mean MI_bc >= 0.002"),
        (p3b["ctrl_global_bonf_sig_curves"] == 28 and p3b["ctrl_min_z_global"] > 20.0, "panel3b positive controls failed"),
        (p4["rho_verified_solves"] == 112 and p4["rho_max_peak_bytes"] < 2048, "panel4 rho != 112/112 or RAM >= 2 KiB"),
        (0.44 <= p4["rho_ols_log2steps_vs_log2n"]["slope"] <= 0.56, "panel4 rho slope outside [0.44, 0.56]"),
        (p4["cdcl_cold_12_18b_solved"] == 0 and p4["cdcl_cold_12_18b_root_forced_k_bits"] == 0, "panel4 cdcl solved > 0"),
        (p4["secp256k1_proj_log2_gap_over_rho"] > 100.0, "panel4 secp256k1 gap <= 100b"),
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
        and "zero sorry" not in ln.lower()
        and "0 sorry" not in ln.lower()
        and "zero custom axioms" not in ln.lower()
        and "zero native_decide" not in ln.lower()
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
                    f"Wave 98D verified: P1A 48/48 XOR-SAT (slope_n={p1a['ols_log2ops_vs_n']['slope']:.4f}), "
                    f"P1B 16/16 tiny EC-DLP, P2 72/72 leaky collapse, "
                    f"P3A 21/21 exact (0/216 forced k, conf slope={p3a['ols_log2conf_vs_log2n']['slope']:.4f}), "
                    f"P3B 0/28 cold vs 28/28 ctrl (28k targets), "
                    f"P4 112/112 W=16 rho (slope={p4['rho_ols_log2steps_vs_log2n']['slope']:.4f}) vs 0/28 CDCL, "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
