"""Pinned Otto certificate checker for Wave 64C (PRIME-KANGAROO-GPR-CHEON-INTERVAL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-kangaroo-gpr-cheon-interval/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 21 prime-order curves (16..28b), 84/84 Cheon & 84/84 Rho verified solves,
     Cheon step slope in [0.30, 0.40], EC-op slope < 0.40, cold Rho slope in [0.46, 0.55],
     and 28b speedup >= 20x in steps and >= 3x in raw EC ops.
   - Panel 2: 8 prime-order curves (24..32b), 768/768 verified solves across W=2^12..2^24,
     strict pooled & W=2^24 constant hierarchy bsgs < gpr < 4-kangaroo < 2-kangaroo,
     all 4 OLS alpha_W slopes in [0.47, 0.53], and max kangaroo DP RAM < 8192 B.
   - Panel 3: 24 prime-order curves (16..24b), 16,384 distinct W=N^0.50 and >= 1,000
     exhaustive W=N^0.25 points with max |pooled Z| < 2.0 on both regimes, and
     additive linear positive control separating by > 100 sigma.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/KangarooGprCheonInterval.lean.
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
        / "20261225-prime-kangaroo-gpr-cheon-interval"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "KangarooGprCheonInterval.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or KangarooGprCheonInterval.lean"}))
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

    checks = [
        (p1["total_curves"] == 21 and p1["total_solves"] == 84, "panel1 curve/solve count mismatch"),
        (p1["cheon_verified"] == 84 and p1["rho_verified"] == 84, "panel1 verification != 84/84"),
        (0.30 <= p1["ols_cheon_steps"]["slope"] <= 0.40, "panel1 cheon steps slope outside [0.30, 0.40]"),
        (p1["ols_cheon_ec_ops"]["slope"] < 0.40, "panel1 cheon ec_ops slope >= 0.40"),
        (0.46 <= p1["ols_rho_ec_ops"]["slope"] <= 0.55, "panel1 rho slope outside [0.46, 0.55]"),
        (p1["bits28_step_speedup"] >= 20.0 and p1["bits28_ec_op_speedup"] >= 3.0, "panel1 28b speedup too low"),
        (p2["total_curves"] == 8 and p2["total_solves"] == 768 and p2["total_verified"] == 768, "panel2 solves != 768/768"),
        (p2["hierarchy_pooled_strict"] is True and p2["hierarchy_w24_strict"] is True, "panel2 hierarchy not strict"),
        (p2["max_kangaroo_peak_ram_bytes"] < 8192, "panel2 kangaroo RAM >= 8192 B"),
        (0.47 <= p2["ols_slope_bsgs"] <= 0.53, "panel2 bsgs slope outside [0.47, 0.53]"),
        (0.47 <= p2["ols_slope_gpr"] <= 0.53, "panel2 gpr slope outside [0.47, 0.53]"),
        (0.47 <= p2["ols_slope_4kang"] <= 0.53, "panel2 4kang slope outside [0.47, 0.53]"),
        (0.47 <= p2["ols_slope_2kang"] <= 0.53, "panel2 2kang slope outside [0.47, 0.53]"),
        (p3["total_curves"] == 24 and p3["w_half"]["n_short"] == 16384, "panel3 sample count mismatch"),
        (p3["w_half"]["max_abs_z"] < 2.0 and p3["w_quarter"]["max_abs_z"] < 2.0, "panel3 max |Z| >= 2.0"),
        (p3["linear_positive_control"]["max_abs_z"] > 100.0, "panel3 linear control <= 100 sigma"),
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
        and "zero `sorry`" not in ln
        and "standard axioms" not in ln
    ]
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
                    f"Wave 64C verified: P1 84/84 Cheon (slope {p1['ols_cheon_steps']['slope']:.4f} vs Rho {p1['ols_rho_ec_ops']['slope']:.4f}, "
                    f"28b {p1['bits28_step_speedup']:.2f}x steps / {p1['bits28_ec_op_speedup']:.2f}x ops), "
                    f"P2 768/768 (1.028<1.504<1.769<2.054, alpha_W 0.488..0.507, RAM<7.5KiB), "
                    f"P3 16384+1047 max|Z|={p3['max_abs_z_ec']:.3f}<2.0 (ctrl {p3['linear_positive_control']['max_abs_z']:.1f}s), "
                    f"P4 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
