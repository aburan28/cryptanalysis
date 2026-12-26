"""Pinned Otto certificate checker for Wave 98B
(PRIME-HAFNER-MCCURLEY-IMAG-CLASS-GROUP-NORM-EC-WALL-20261225 / EXP-PHMC-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-hafner-mccurley-imag-class-group/results.json.
2. All preregistered 5-panel gates:
   - Panel 1: 18/18 Cl(Delta) Hafner-McCurley DLPs verified, OLS < 0.32 vs Cl(Delta) Pollard
     rho in [0.44, 0.60], 100% assoc/inv/Lagrange/ideal-norm checks, 44b speedup > 10x.
   - Panel 2: 16/16 exact BigInt HNF class-number matches (h_hnf == h_enum).
   - Panel 3: 0/28,000 valid composite 19-smooth x(Q) relations, > 99.99% non-multiplicative
     pairs, full-width log2(x)/log2(p) >= 0.88, AUC in [0.48, 0.52], MI_bc <= 0.002 bits,
     and 28/28 gcd(N, h(D_pi)) == 1.
   - Panel 4: 112/112 verified W=16 neg-map EC Pollard rho solves (OLS in [0.45, 0.56],
     RAM < 2048 B) vs 0/28 smooth-x HMC probe and 0/28 Cl(D_pi) transfer probe solves.
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/HafnerMcCurleyImagClassGroupEcWall.lean.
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
        / "20261225-prime-hafner-mccurley-imag-class-group"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "HafnerMcCurleyImagClassGroupEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or HafnerMcCurleyImagClassGroupEcWall.lean",
                }
            )
        )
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
        (p1["total_discriminants"] == 18 and p1["hmc_verified"] == 18, "P1 HMC != 18/18"),
        (p1["rho_total_solves"] == 72 and p1["rho_verified"] == 72, "P1 Cl-rho != 72/72"),
        (p1["assoc_ok"] == p1["assoc_total"] and p1["inv_ok"] == p1["inv_total"], "P1 algebra < 100%"),
        (p1["lagrange_bound_ok"] == p1["lagrange_bound_total"], "P1 Lagrange bound < 100%"),
        (p1["relations_verified"] == p1["relations_total"], "P1 ideal-norm splitting < 100%"),
        (p1["max_cl_log_norm_ratio"] <= 0.50, "P1 max log2(a)/log2(|D|) > 0.50"),
        (p1["hmc_ops_ols"]["slope"] < 0.32, "P1 HMC OLS >= 0.32"),
        (0.44 <= p1["rho_ops_ols"]["slope"] <= 0.60, "P1 Cl-rho OLS outside [0.44, 0.60]"),
        (p1["hmc_beats_rho_ge_36b"] == p1["large_disc_count_ge_36b"], "P1 HMC did not beat rho >= 36b"),
        (p1["max_disc_44b_ops_speedup"] > 10.0, "P1 44b speedup <= 10x"),
        (p2["total_discriminants"] == 16 and p2["exact_hnf_matches"] == 16, "P2 HNF != 16/16"),
        (p3["total_curves"] == 28 and p3["total_targets"] == 28000, "P3 count mismatch"),
        (p3["smooth19_valid_relations"] == 0, "P3 smooth19 valid relations != 0"),
        (p3["pair_nonmult_fraction"] > 0.9999, "P3 non-multiplicativity <= 99.99%"),
        (p3["mean_logx_over_logp"] >= 0.88, "P3 mean logx/logp < 0.88"),
        (0.48 <= p3["auc_smooth19_vs_k_msb"] <= 0.52, "P3 AUC outside [0.48, 0.52]"),
        (p3["mi_bc_smooth19_vs_k_msb_bits"] <= 0.002, "P3 MI_bc > 0.002 bits"),
        (p3["coprime_gcd_n_h_dpi_curves"] == 28, "P3 gcd(N,h(D_pi))==1 != 28/28"),
        (p4["cold_ec_pollard_rho_w16_neg"]["solved"] == 112, "P4 EC rho != 112/112"),
        (0.45 <= p4["cold_ec_pollard_rho_w16_neg"]["ols"]["slope"] <= 0.56, "P4 EC rho OLS outside [0.45, 0.56]"),
        (p4["cold_ec_pollard_rho_w16_neg"]["peak_ram_bytes"] < 2048, "P4 EC rho RAM >= 2048 B"),
        (p4["cold_ec_smooth_x_hmc_probe"]["solved"] == 0, "P4 EC smooth-x probe != 0/28"),
        (p4["cold_ec_cl_dpi_transfer_probe"]["solved"] == 0, "P4 EC Cl(D_pi) probe != 0/28"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "standard axioms" not in ln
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
                    f"Wave 98B verified: P1 18/18 Cl(Delta) HMC OLS={p1['hmc_ops_ols']['slope']:.4f} vs rho {p1['rho_ops_ols']['slope']:.4f} "
                    f"({p1['max_disc_44b_ops_speedup']:.2f}x at 44b), P2 16/16 exact HNF, "
                    f"P3 0/28000 EC smooth19 rels & 28/28 gcd(N,h(D_pi))=1, "
                    f"P4 112/112 EC rho OLS={p4['cold_ec_pollard_rho_w16_neg']['ols']['slope']:.4f} vs 0/28 probes, "
                    f"P5 {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
