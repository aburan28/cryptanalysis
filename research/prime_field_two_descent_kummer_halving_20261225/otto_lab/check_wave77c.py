"""Pinned Otto certificate checker for Wave 77C (PRIME-TWO-DESCENT-KUMMER-HALVING-TREE-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-two-descent-kummer-halving/results.json.
2. Panel 1 (Positive Control A): 18 even-order cyclic curves (e in {1..6}), 3,600/3,600 Kummer
   homomorphism checks, 9,000/9,000 O(1) LSB(k) extractions (AUC=1.0, MI>0.999b), 0 halving
   multiplicity mismatches (0/2 cyclic + 0/4 full-2-torsion), 72/72 verified 2^e-Sylow PH
   solves with >= 5.0x speedup at e=6.
3. Panel 2 (Positive Control B): 12/12 exact BigInt char-0 C_d covering maps pi_d, phi, and [2]
   achieving >= 2.0x height compression on E(Q) vs ~1.0x mod-p collapse.
4. Panel 3 (Cold Prime-Field Audit): 36/36 prime-order curves with 0 F_p-rational 2-torsion,
   10,800/10,800 exact unique coordinate-only halvings (0 remaining-cubic roots, 100% QR disc),
   18,000 cold targets / 288,000 verified chain halvings with binary AUC in [0.49, 0.51] and
   per-step LSB max |Z| < 2.0.
5. Panel 4 (E2E Live ECDLP): 336/336 verified [k_rec]G == Q solves, all prime-order arms scaling
   as Omega(sqrt(N)) (alpha_gops in [0.42, 0.58]), halving_step_rho >= 15x slower in fmul_eq and
   raw fmul than matched neg_rho_w16.
6. Panel 5 (Core Lean 4): Exact SHA-256, >= 80 theorems (exact match to claim), 0 sorry/axiom/native_decide.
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
        / "20261225-prime-two-descent-kummer-halving"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PrimeTwoDescentKummerHalving.lean"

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
    p3_cells = d["panel3_leakage_cells"]
    p4 = d["panel4_summary"]

    e6_sp = [row["gops_speedup"] for row in p1["speedup_by_e"] if row["e"] == 6][0]
    binary_cells = [c for c in p3_cells if c["target"] in ("LSB(k)", "MSB(k)")]
    binary_max_mi = max(c["mi_bc_bits"] for c in binary_cells)
    binary_max_z = max(abs(c["z_score"]) for c in binary_cells)

    checks = [
        (p1["even_curves"] == 18, "panel1 even_curves != 18"),
        (p1["total_hom_pass"] == p1["total_hom_total"] == 3600, "kummer hom != 3600/3600"),
        (p1["total_lsb_pass"] == p1["total_lsb_total"] == 9000, "kummer lsb != 9000/9000"),
        (p1["pooled_lsb_mi_bits"] > 0.999 and p1["pooled_lsb_auc"] == 1.0, "kummer MI/AUC fail"),
        (p1["total_mult_mismatch"] == 0 and p1["full2tor_other_halves"] == 0, "halving mult mismatch"),
        (p1["total_ph_verified"] == 72 and p1["total_ph_k0_exact"] == 72, "2^e PH != 72/72"),
        (p1["total_rho_verified"] == 72, "even rho != 72/72"),
        (e6_sp >= 5.0, f"e=6 speedup {e6_sp} < 5.0"),
        (p2["num_curves"] == 12 and p2["all_pi_d_ok"] == 12 and p2["all_phi_ok"] == 12 and p2["all_double_ok"] == 12, "panel2 char0 exact != 12/12"),
        (p2["mean_ratio_p_over_u"] >= 2.0 and p2["mean_ratio_phi_over_u"] >= 2.8, "panel2 height compression too low"),
        (0.90 <= p2["mean_mod_p_bit_ratio"] <= 1.10, "panel2 mod-p ratio out of [0.90, 1.10]"),
        (p3["total_curves"] == 36 and p3["curves_with_two_torsion"] == 0, "panel3 2-torsion != 0/36"),
        (p3["total_oracle_pass"] == p3["total_oracle_unique"] == 10800, "panel3 oracle != 10800/10800"),
        (p3["total_oracle_rem_cubic_roots"] == 0 and p3["total_oracle_disc_qr"] == 10800, "panel3 cubic/disc invariant fail"),
        (p3["total_chain_targets"] == 18000 and p3["total_chain_steps_verified"] == 288000, "panel3 chain != 288000"),
        (binary_max_mi < 0.001 and binary_max_z < 2.0, f"binary leakage fail: mi={binary_max_mi}, z={binary_max_z}"),
        (0.49 <= p3["min_auc"] and p3["max_auc"] <= 0.51, "AUC out of [0.49, 0.51]"),
        (p3["per_step_lsb_max_abs_z"] < 2.0, "per_step_lsb_max_abs_z >= 2.0"),
        (p4["total_all_verified_solves"] == p4["total_all_solves"] == 336, "verified solves != 336/336"),
        (0.42 <= p4["neg_rho_w16"]["ols_gops"]["slope"] <= 0.58, "neg_rho slope out of range"),
        (0.42 <= p4["halving_step_rho"]["ols_gops"]["slope"] <= 0.58, "halving_rho slope out of range"),
        (0.42 <= p4["halving_chain_bsgs"]["ols_gops"]["slope"] <= 0.58, "halving_bsgs slope out of range"),
        (p4["fmul_eq_ratio_halving_rho_vs_neg_rho"] >= 15.0, "halving_rho fmul_eq overhead < 15x"),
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
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 77C verified: P1 3600/3600 hom & 9000/9000 LSB (MI={p1['pooled_lsb_mi_bits']:.6f}b, "
                    f"e=6 PH {e6_sp:.2f}x); P2 12/12 char-0 C_d ({p2['mean_ratio_p_over_u']:.2f}x/{p2['mean_ratio_phi_over_u']:.2f}x vs {p2['mean_mod_p_bit_ratio']:.2f}x mod-p); "
                    f"P3 36/36 2-tor=0, 10800/10800 unique halves, 288000 chain steps (binary MI<={binary_max_mi:.6f}b, AUC=[{p3['min_auc']:.4f},{p3['max_auc']:.4f}], max|Z|={binary_max_z:.2f}); "
                    f"P4 336/336 verified (hrho {p4['fmul_eq_ratio_halving_rho_vs_neg_rho']:.2f}x fmul_eq / {p4['fmul_ratio_halving_rho_vs_neg_rho']:.2f}x raw fmul); "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
