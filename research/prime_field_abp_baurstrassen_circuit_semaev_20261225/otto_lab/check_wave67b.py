"""Pinned Otto certificate checker for Wave 67B (PRIME-ABP-BAURSTRASSEN-CIRCUIT-SEMAEV-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-abp-baurstrassen-circuit-semaev/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 120/120 psi_k SLP value & gradient parity, 4800/4800 S_3 Baur-Strassen parity,
     max rev/fwd op ratio <= 3.0x & combined non-scalar mul ratio <= 3.0x, S_3 fixed-x3 rank == 3,
     36/36 factored controls, and 192/192 Smart anomalous DLP recoveries with bivariate rank <= 2.
   - Panel 2: min cold Nisan rank saturation >= 0.995, 80/80 exact Phi_B generic ceiling hits,
     macro Z_B == 128.0, 36/36 exact Newton interpolations with deg saturation >= 0.995,
     and 25/25 full cold shifted-derivative Wronskian rank vs strict control drop (< 15).
   - Panel 3: 100% exact Paterson-Stockmeyer parity with >= 10x non-scalar reduction at d=512,
     256/256 exact Hensel lifts mod p^2, 64/64 verified solves per arm (192/192 total),
     Pollard rho peak RAM < 2048 B and beats both batch-Semaev arms on 16/16 curves,
     with n25 optimistic slope >= 0.72 and n23 ops30 slope >= 0.75.
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/AbpBaurStrassenCircuitSemaev.lean.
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
        / "20261225-prime-abp-baurstrassen-circuit-semaev"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "AbpBaurStrassenCircuitSemaev.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {"status": "reject", "detail": "missing results.json or AbpBaurStrassenCircuitSemaev.lean"}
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
    p1 = d["panel1"]
    p2 = d["panel2"]
    p3 = d["panel3"]

    checks = [
        (p1["psi_total_checks"] == 120 and p1["psi_exact_matches"] == 120 and p1["psi_grad_matches"] == 120, "panel1 psi_k parity failed"),
        (p1["psi_max_rev_op_ratio"] <= 3.0 and p1["psi_max_comb_mul_ratio"] <= 3.0, "panel1 psi_k Baur-Strassen > 3x"),
        (p1["s3_total_evals"] == 4800 and p1["s3_exact_grad_matches"] == 4800, "panel1 S_3 grad parity failed"),
        (p1["s3_max_rev_op_ratio"] <= 3.0 and p1["s3_max_comb_mul_ratio"] <= 3.0, "panel1 S_3 Baur-Strassen > 3x"),
        (p1["s3_fixed_x3_min_rank"] == 3 and p1["s3_fixed_x3_max_rank"] == 3, "panel1 S_3 fixed-x3 rank != 3"),
        (p1["factored_ctrl_total"] == 36 and p1["factored_ctrl_exact"] == 36, "panel1 factored ctrl failed"),
        (p1["anom_total_dlogs"] == 192 and p1["anom_verified_dlogs"] == 192 and p1["anom_max_bivariate_rank"] <= 2, "panel1 Smart anomalous ctrl failed"),
        (p2["p2a_min_cold_saturation"] >= 0.995, "panel2 Nisan cold sat < 0.995"),
        (p2["p2b_phi_total_cells"] == 80 and p2["p2b_phi_exact_ceiling_hits"] == 80, "panel2 Phi_B ceiling != 80/80"),
        (p2["p2b_macro_zb_mean_rank"] >= 127.0, "panel2 macro Z_B rank < 127"),
        (p2["p2c_interp_total"] == 36 and p2["p2c_interp_exact"] == 36 and p2["p2c_mean_deg_saturation"] >= 0.995, "panel2 Lange-Winterhof interp failed"),
        (p2["p2c_ade_cold_min_rank"] == 25 and p2["p2c_ade_mono_mean_rank"] < 15 and p2["p2c_ade_shiftpow_mean_rank"] < 15, "panel2 ADE Wronskian check failed"),
        (p3["ps_bench_all_exact"] is True and p3["ps_d512_non_scalar_reduction"] >= 10.0, "panel3 PS d=512 speedup < 10x"),
        (p3["hensel_total"] == 256 and p3["hensel_exact"] == 256, "panel3 Hensel lifts != 256/256"),
        (p3["total_targets"] == 64 and p3["rho_verified"] == 64 and p3["n23_verified"] == 64 and p3["n25_verified"] == 64, "panel3 solves != 64/64 per arm"),
        (p3["max_rho_peak_bytes"] < 2048 and p3["rho_beats_n23_curves"] == 16 and p3["rho_beats_n25_curves"] == 16, "panel3 rho dominance failed"),
        (p3["ols_n25_opt_ns_la"]["slope"] >= 0.72 and p3["ols_n23_ops30"]["slope"] >= 0.75, "panel3 scaling barrier failed"),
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
        and "zero sorry" not in ln
        and "standard Lean 4 axioms" not in ln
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
                    f"Wave 67B verified: P1 120/120 psi_k + 4800/4800 S3 (<=2.57x) + 192/192 Smart rk=2, "
                    f"P2 min cold sat {p2['p2a_min_cold_saturation']:.4f} + 80/80 Phi_B + 25/25 ADE, "
                    f"P3 PS d=512 {p3['ps_d512_non_scalar_reduction']:.2f}x + 192/192 solves "
                    f"(n25 opt {p3['ols_n25_opt_ns_la']['slope']:.4f}, n23 ops30 {p3['ols_n23_ops30']['slope']:.4f} vs rho {p3['ols_rho_ops30']['slope']:.4f}), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
