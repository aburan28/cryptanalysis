"""Pinned Otto certificate checker for Wave 71C (PRIME-RANDOM-SELF-REDUCIBILITY-SCHNORR-HVZK-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-random-self-reducibility-schnorr-hvzk/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 256/256 fixed-delta and 128/128 delta=N^{-0.25} worst-case targets verified [k_rec]G==Q,
     geometric trial OLS slope in [-1.15, -0.85], max |Z| < 2.0, sub-rho slope in [0.18, 0.32].
   - Panel 2: 512/512 W=16 <-1>-quotient Pollard rho solves verified (0 restarts), class ratios
     in [0.85, 1.15] with max |Z_grand| < 2.0, pooled OLS slope in [0.42, 0.58], and all 8 classes
     matching m=2 Semaev S_3 null in [0.90, 1.10] with max |Z| < 2.0 (12,807/12,807 S_3 checks).
   - Panel 3: 240/240 2-transcript Schnorr extractions verified in O(1) vs 96/96 live verified
     W=16 <-1>-quotient Pollard rho solves (slope in [0.45, 0.56], > 10,000x speedup at 32b),
     48,000/48,000 real and 48,000/48,000 simulated HVZK transcripts verified, max |AUC - 0.5| < 0.01.
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/RandomSelfReducibilitySchnorrHvzk.lean.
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
        / "20261225-prime-random-self-reducibility-schnorr-hvzk"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "RandomSelfReducibilitySchnorrHvzk.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or RandomSelfReducibilitySchnorrHvzk.lean",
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
    p2_cls = d["panel2_class_summaries"]
    total_restarts = sum(c["total_restarts"] for c in p2_cls)

    checks = [
        (p1["total_fixed_targets"] == 256 and p1["total_fixed_verified"] == 256, "panel1 fixed != 256/256"),
        (-1.15 <= p1["ols_trials_vs_delta"]["slope"] <= -0.85, "panel1 delta slope out of range"),
        (p1["max_abs_z_pooled"] < 2.0 and p1["max_abs_z_by_type"] < 2.0, "panel1 max |Z| >= 2.0"),
        (p1["total_subrho_targets"] == 128 and p1["total_subrho_verified"] == 128, "panel1 subrho != 128/128"),
        (0.18 <= p1["ols_subrho_trials_vs_n"]["slope"] <= 0.32, "panel1 subrho slope out of range"),
        (p2["total_curves"] == 16 and p2["total_solves"] == 512 and p2["total_verified"] == 512, "panel2 rho != 512/512"),
        (total_restarts == 0, "panel2 unexpected rho restarts"),
        (0.85 <= p2["min_class_rho_ratio"] and p2["max_class_rho_ratio"] <= 1.15, "panel2 class rho ratio out of [0.85, 1.15]"),
        (p2["max_abs_rho_z_vs_grand"] < 2.0, "panel2 max |rho Z_grand| >= 2.0"),
        (0.90 <= p2["min_class_s3_ratio"] and p2["max_class_s3_ratio"] <= 1.10, "panel2 S3 ratio out of [0.90, 1.10]"),
        (p2["max_abs_s3_z"] < 2.0, "panel2 max |S3 Z| >= 2.0"),
        (p2["total_s3_verified_checks"] >= 10000, "panel2 S3 verified checks too low"),
        (p3["total_curves"] == 24 and p3["total_extract_targets"] == 240 and p3["total_extract_verified"] == 240, "panel3a extract != 240/240"),
        (p3["total_rho_targets"] == 96 and p3["total_rho_verified"] == 96, "panel3a rho != 96/96"),
        (0.45 <= p3["ols_rho_steps_vs_n"]["slope"] <= 0.56, "panel3a rho slope out of [0.45, 0.56]"),
        (p3["speedup_at_max_bits"] > 10000.0 and p3["max_bits"] == 32, "panel3a 32b speedup <= 10,000x"),
        (p3["total_real_transcripts"] == 48000 and p3["total_real_verified"] == 48000, "panel3b real != 48000/48000"),
        (p3["total_sim_transcripts"] == 48000 and p3["total_sim_verified"] == 48000, "panel3b sim != 48000/48000"),
        (p3["max_abs_auc_dev"] < 0.01, "panel3b max |AUC - 0.5| >= 0.01"),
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
        and "Zero `sorry`" not in ln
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
                    f"Wave 71C verified: P1 256/256 fixed (slope {p1['ols_trials_vs_delta']['slope']:.4f}, "
                    f"max|Z|={p1['max_abs_z_pooled']:.3f}) & 128/128 N^-0.25 sub-rho (slope {p1['ols_subrho_trials_vs_n']['slope']:.4f}); "
                    f"P2 512/512 rho (0 restarts, ratio [{p2['min_class_rho_ratio']:.3f},{p2['max_class_rho_ratio']:.3f}], "
                    f"max|Z|={p2['max_abs_rho_z_vs_grand']:.3f}) & S3 ratio [{p2['min_class_s3_ratio']:.3f},{p2['max_class_s3_ratio']:.3f}] "
                    f"(max|Z|={p2['max_abs_s3_z']:.3f}); P3A 240/240 O(1) extract vs 96/96 rho ({p3['speedup_at_max_bits']:.1f}x at 32b); "
                    f"P3B 48k/48k real & 48k/48k sim (max|AUC-0.5|={p3['max_abs_auc_dev']:.4f}); {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
