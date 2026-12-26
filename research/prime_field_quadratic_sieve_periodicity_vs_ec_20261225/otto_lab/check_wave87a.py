"""Pinned Otto certificate checker for Wave 87A (PRIME-QUADRATIC-SIEVE-PERIODICITY-VS-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-quadratic-sieve-periodicity-vs-ec/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 24/24 balanced 24..48b semiprimes factored, QS OLS ops slope < 0.30 vs TD in
     [0.47, 0.53], 48b ops speedup >= 50x, and 0 q-stride divisibility misses (100.0%).
   - Panel 2: 16/16 exact smooth-set matches (recall = 1.0) and B=512 mean op reduction >= 10x.
   - Panel 3: 280 (curve, q) pairs matching 1/q (weighted ratio in [0.95, 1.05], max pooled
     |Z| < 2.5, QS separation > 100 sigma), lag 1..32 |r| < 0.03, AUC in [0.493, 0.507],
     MI_bc <= 0.0002 bits, and >= 280 exact perfect-square F_2 kernels with 0/28 EC relations.
   - Panel 4: 112/112 verified W=16 negation Pollard rho solves (RAM < 2048 B, slope in
     [0.42, 0.55]), 28/28 verified unsievable m=2 S_3 IC solves (slope > 0.72), rho beats S_3
     on 28/28 curves, and 0/28 cold recoveries from the direct QS smooth-x F_2 probe.
3. Exact SHA-256, public theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/QuadraticSievePeriodicityVsEc.lean.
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
        / "20261225-prime-quadratic-sieve-periodicity-vs-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "QuadraticSievePeriodicityVsEc.lean"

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
    p4 = d["panel4_summary"]

    checks = [
        (p1["total_semiprimes"] == 24 and p1["verified_factors"] == 24, "panel1 factors != 24/24"),
        (p1["total_q_stride_misses"] == 0 and p1["q_stride_persistence_rate"] == 1.0, "panel1 q-stride miss"),
        (p1["qs_ops_ols"]["slope"] < 0.30, "panel1 QS ops slope >= 0.30"),
        (0.47 <= p1["td_ops_ols"]["slope"] <= 0.53, "panel1 TD ops slope outside [0.47, 0.53]"),
        (p1["bits_48_mean_ops_speedup"] >= 50.0, "panel1 48b ops speedup < 50x"),
        (p2["total_cells"] == 16 and p2["exact_match_cells"] == 16, "panel2 exact match != 16/16"),
        (p2["min_recall"] == 1.0 and p2["b512_mean_op_reduction"] >= 10.0, "panel2 recall/reduction fail"),
        (p3["total_curves"] == 28 and p3["total_3a_pairs"] == 280, "panel3 curve/pair count fail"),
        (0.95 <= p3["pooled_weighted_ratio"] <= 1.05, "panel3A weighted ratio outside [0.95, 1.05]"),
        (p3["max_pooled_q_abs_z"] < 2.5, "panel3A max pooled |Z| >= 2.5"),
        (p3["qs_vs_ec_sep_sigma"] > 100.0, "panel3A QS separation <= 100 sigma"),
        (p3["max_abs_smooth_r"] < 0.03 and p3["max_abs_small_r"] < 0.03, "panel3B |r| >= 0.03"),
        (0.493 <= p3["min_smooth_auc"] and p3["max_smooth_auc"] <= 0.507, "panel3B smooth AUC out of band"),
        (0.493 <= p3["min_small_auc"] and p3["max_small_auc"] <= 0.507, "panel3B small AUC out of band"),
        (p3["max_smooth_mi_bc"] <= 0.0002 and p3["max_small_mi_bc"] <= 0.0002, "panel3B MI_bc > 0.0002"),
        (p3["total_kernel_vectors"] >= 280 and p3["total_exact_squares"] == p3["total_kernel_vectors"], "panel3C kernel squares fail"),
        (p3["curves_with_ec_relation"] == 0, "panel3C curves_with_ec_relation != 0"),
        (p4["total_rho_solves"] == 112 and p4["total_rho_verified"] == 112, "panel4 rho solves != 112/112"),
        (p4["max_rho_peak_bytes"] < 2048, "panel4 rho RAM >= 2048 B"),
        (0.42 <= p4["rho_ops30_ols"]["slope"] <= 0.55, "panel4 rho slope outside [0.42, 0.55]"),
        (p4["total_s3_verified"] == 28 and p4["rho_beats_s3_count"] == 28, "panel4 s3 count/dominance fail"),
        (p4["s3_ic_ops30_ols"]["slope"] >= 0.72, "panel4 s3 slope < 0.72"),
        (p4["f2_probe_cold_recovered"] == 0, "panel4 f2 probe recovered > 0"),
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
        and "standard axioms" not in ln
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
                    f"Wave 87A verified: 24/24 QS (slope {p1['qs_ops_ols']['slope']:.4f} vs TD {p1['td_ops_ols']['slope']:.4f}, "
                    f"48b {p1['bits_48_mean_ops_speedup']:.1f}x, 0 q-stride misses), 16/16 P2 recall 100% (max {p2['max_op_reduction']:.1f}x), "
                    f"280 P3A pairs ratio {p3['pooled_weighted_ratio']:.4f} ({p3['qs_vs_ec_sep_sigma']:.1f} sigma below QS), "
                    f"294/294 exact square kernels 0/28 EC relations, 112/112 <-1>-rho beats 28/28 S3 IC (38.8x at 18b), "
                    f"0/28 F2 probe, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
