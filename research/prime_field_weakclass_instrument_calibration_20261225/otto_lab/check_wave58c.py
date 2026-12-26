"""Pinned Otto V0-certificate verifier for Wave 58C (PRIME-WEAKCLASS-INSTRUMENT-CALIBRATION-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-weakclass-instrument-calibration/results.json.
2. All preregistered integrity and Detect-or-Blind gates across all 6 instruments and 240 curves:
   - 240 strictly prime-order curves (192 natural + 48 A/A), Class B 16/16/16 for k in {3,4,6}
   - QTT SVD Frobenius err < 1e-9, Bluestein DFT cross-check err < 1e-6
   - I1 L12 non-saturated null in [34, 44], rank4 <= 4.0 (> 100 sigma sep), Classes A/B/C/AA blind (p > 0.01)
   - I2 Classes A/B/C(B_int)/AA blind (p > 0.01), Class C B_zeta corr_3 == 1.0 (p < 1e-6) & max vs B_rand p < 0.01
   - I3 planted controls 100% detected (240/240 k=2 <= 18, 240/240 quad <= 11, 48/48 lambda == 6), A/B/D/AA 48/48 full rank
   - I4 Classes A/B/C(B_x)/AA blind (p > 0.01), Class C B_zeta yield >= 1.25x (p < 1e-6), 100% orbit equivariance, nontrivial <= 1.05x
   - I5 Smart 48/48 live verified solves on Class A, 0/192 false positives
   - I6 MOV Tate 48/48 live verified bilinear & BSGS solves on Class B, 0/192 false positives
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/WeakClassInstrumentCalibration.lean.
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
        / "20261225-prime-weakclass-instrument-calibration"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "WeakClassInstrumentCalibration.lean"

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
    ps = d["panel_summary"]
    i1 = d["i1_qtt_summary"]
    i2 = d["i2_charsum_summary"]
    i3 = d["i3_poly_rank_summary"]
    i4 = d["i4_sumset_summary"]
    i5 = d["i5_smart_summary"]
    i6 = d["i6_mov_tate_summary"]

    checks = [
        (ps["total_curves"] == 240 and ps["natural_curves"] == 192 and ps["aa_null_curves"] == 48, "curve count mismatch"),
        (ps["all_strictly_prime_order"] is True, "not strictly prime order"),
        (ps["class_b_k_counts"] == {"k3": 16, "k4": 16, "k6": 16}, "class B k counts != 16/16/16"),
        (ps["max_qtt_frob_err"] < 1e-9, "QTT Frobenius error >= 1e-9"),
        (ps["max_dft_crosscheck_err"] < 1e-6, "Bluestein DFT cross-check error >= 1e-6"),
        (34.0 <= i1["l12_controls"]["null_r_eff_mean"] <= 44.0, "I1 L12 null out of non-saturated band"),
        (i1["l12_controls"]["rank4_r_eff"] <= 4.0001 and i1["l12_controls"]["rank4_z_sep"] > 100.0, "I1 rank4 control failed"),
        (i1["l12_a_vs_d"]["welch_p"] > 0.01 and i1["l12_b_vs_d"]["welch_p"] > 0.01 and i1["l12_c_vs_d"]["welch_p"] > 0.01, "I1 L12 natural class unexpected rejection"),
        (i1["l12_aa_vs_d"]["welch_p"] > 0.01 and i1["l10_aa_vs_d"]["welch_p"] > 0.01, "I1 A/A null failed"),
        (i2["a_vs_d"]["welch_p"] > 0.01 and i2["b_vs_d"]["welch_p"] > 0.01 and i2["c_int_vs_d"]["welch_p"] > 0.01, "I2 natural blind check failed"),
        (i2["aa_vs_d"]["welch_p"] > 0.01, "I2 A/A null failed"),
        (i2["class_c_corr3_zeta_min"] >= 0.999999 and i2["corr3_zeta_vs_int"]["welch_p"] < 1e-6, "I2 Class C B_zeta corr3 failed"),
        (i2["c_zeta_vs_c_rand"]["welch_p"] < 0.01, "I2 Class C B_zeta vs B_rand contraction failed"),
        (i3["full_rank_class_a"] == 48 and i3["full_rank_class_b"] == 48 and i3["full_rank_class_d"] == 48 and i3["full_rank_class_aa"] == 48, "I3 natural full rank failed"),
        (i3["ctrl_k2_detected"] == 240 and i3["ctrl_quad_detected"] == 240 and i3["ctrl_lambda_detected"] == 48, "I3 planted controls failed"),
        (i4["ys_a_vs_d"]["welch_p"] > 0.01 and i4["ys_b_vs_d"]["welch_p"] > 0.01 and i4["ys_c_int_vs_d"]["welch_p"] > 0.01, "I4 natural blind check failed"),
        (i4["ys_aa_vs_d"]["welch_p"] > 0.01 and i4["cov_aa_vs_d"]["welch_p"] > 0.01, "I4 A/A null failed"),
        (i4["ys_c_zeta_vs_d"]["mean_a"] >= 1.25 and i4["ys_c_zeta_vs_d"]["welch_p"] < 1e-6, "I4 Class C B_zeta yield failed"),
        (i4["class_c_orbit_equiv_zeta_min"] >= 0.999999, "I4 Class C orbit equivariance < 1.0"),
        (i4["ys_c_zeta_nontrivial_vs_d"]["mean_a"] <= 1.05, "I4 Class C nontrivial yield did not collapse"),
        (i5["class_a_detected"] == 48 and i5["class_a_solved_verified"] == 48 and i5["non_a_all_fp"] == 0, "I5 Smart detector failed"),
        (i6["class_b_detected"] == 48 and i6["class_b_bilinear_verified"] == 48 and i6["class_b_ecdlp_verified"] == 48 and i6["non_b_all_fp"] == 0, "I6 MOV Tate detector failed"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    no_block = re.sub(r"/-.*?-/", "", lean_text, flags=re.S)
    code_lines = [ln for ln in no_block.splitlines() if not ln.strip().startswith("--")]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 58C verified: 240 strictly prime-order curves (48/class + 48 A/A), "
                    f"I1 L12 r_eff={i1['l12_a_vs_d']['mean_b']:.2f} vs rank4=4.00 ({i1['l12_controls']['rank4_z_sep']:.1f} sigma), "
                    f"I2 C_zeta corr3=1.000 (p={i2['corr3_zeta_vs_int']['welch_p']:.2e}), "
                    f"I4 C_zeta={i4['ys_c_zeta_vs_d']['mean_a']:.3f}x (p={i4['ys_c_zeta_vs_d']['welch_p']:.2e}, NT={i4['ys_c_zeta_nontrivial_vs_d']['mean_a']:.3f}x), "
                    f"I5 Smart 48/48 (0 FP), I6 MOV Tate 48/48 (0 FP), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
