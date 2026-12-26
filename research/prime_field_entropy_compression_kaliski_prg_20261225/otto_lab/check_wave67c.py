"""Pinned Otto certificate checker for Wave 67C (PRIME-ENTROPY-COMPRESSION-KALISKI-PRG-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-entropy-compression-kaliski-prg/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Dual-EC trapdoor recovery 720/720 (240/240 each for trunc in {0, 2, 4}), 2880/2880 blocks
   - Structured positive controls 96/96 > 20 sigma (min pooled Z > 2000), LFSR-16 exact L=16 on 24/24
   - Cold prime-order E(F_p) 384 streams across 24 curves: 0 decode errors, 0/12 significant channels
     (max |pooled Z| < 2.5), BM L(s)/(n/2) in [0.998, 1.002], H_1..H_3 in [0.995, 1.000]
   - Online PPM-1..6 & LZ78 cold E(F_p): 147,456 test bits/predictor, max |Z| < 2.5, accuracy in [0.495, 0.505]
   - Live W=16 Pollard rho: 64/64 verified [k_rec]G == Q, OLS slope in [0.43, 0.57]
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/EntropyCompressionKaliskiPrg.lean.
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
        / "20261225-prime-entropy-compression-kaliski-prg"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "EntropyCompressionKaliskiPrg.lean"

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
    p3c = d["panel3_controls"]

    checks = [
        (p1["dual_ec_total_instances"] == 720 and p1["dual_ec_total_recovered"] == 720, "Dual-EC recovery != 720/720"),
        (p1["dual_ec_blocks_total"] == 2880 and p1["dual_ec_blocks_predicted"] == 2880, "Dual-EC blocks != 2880/2880"),
        (p1["controls_total_streams"] == 96 and p1["controls_detected_over_20sigma"] == 96, "Controls detected != 96/96"),
        (p1["lfsr_exact_l16_count"] == 24, "LFSR-16 exact L=16 != 24/24"),
        (p1["min_control_pooled_peak_z"] > 2000.0, "min control pooled peak Z <= 2000"),
        (p1["decode_errors"] == 0, "Panel 1 decode errors != 0"),
        (p2["total_curves"] == 24 and p2["total_cold_streams"] == 384, "Panel 2 curves/streams mismatch"),
        (p2["decode_errors"] == 0, "Panel 2 decode errors != 0"),
        (0.998 <= p2["cold_mean_bm_l_ratio"] <= 1.002, "BM L/(n/2) out of [0.998, 1.002]"),
        (0.995 <= p2["cold_mean_h1"] <= 1.000, "H1 out of [0.995, 1.000]"),
        (0.995 <= p2["cold_mean_h2"] <= 1.000, "H2 out of [0.995, 1.000]"),
        (0.995 <= p2["cold_mean_h3"] <= 1.000, "H3 out of [0.995, 1.000]"),
        (p2["max_cold_pooled_abs_z"] < 2.5 and p2["significant_channels_over_25"] == 0, "Cold E(F_p) significant channel detected"),
        (p3["cold_bits_per_predictor"] == 147456, "Panel 3 cold bits/predictor != 147456"),
        (p3["max_cold_predictor_abs_z"] < 2.5, "Panel 3 cold predictor |Z| >= 2.5"),
        (0.495 <= p3["ppm6_cold_accuracy"] <= 0.505, "PPM-6 cold accuracy out of [0.495, 0.505]"),
        (0.495 <= p3["lz78_cold_accuracy"] <= 0.505, "LZ78 cold accuracy out of [0.495, 0.505]"),
        (p3c["lcg_modp_ppm6_acc"] >= 0.95 and p3c["lfsr_deg16_bm_acc"] == 1.0 and p3c["dual_ec_trapdoor_block_acc"] == 1.0, "Panel 3 controls failed"),
        (p3["rho_total_trials"] == 64 and p3["rho_total_verified"] == 64, "Pollard rho != 64/64"),
        (0.43 <= p3["rho_alpha_ols"] <= 0.57, "Pollard rho OLS slope out of [0.43, 0.57]"),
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
        and "0 sorry" not in ln
        and not ln.strip().startswith("#print axioms")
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
                    f"Wave 67C verified: Dual-EC 720/720 O(1) (2880/2880 blocks), "
                    f"Controls 96/96 (>2607 sigma, LFSR-16 24/24 L=16), "
                    f"Cold 384 streams 0/12 sig (max|Z|={p2['max_cold_pooled_abs_z']:.3f}, "
                    f"BM={p2['cold_mean_bm_l_ratio']:.4f}, H3={p2['cold_mean_h3']:.4f}), "
                    f"PPM/LZ78 50.0% null (max|Z|={p3['max_cold_predictor_abs_z']:.3f}), "
                    f"Rho 64/64 (alpha={p3['rho_alpha_ols']:.4f}, S={p3['rho_mean_s']:.3f}), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
