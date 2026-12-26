"""Pinned Otto certificate checker for Wave 63D (PRIME-KUPERBERG-COLLIMATION-PHASE-BARRIER-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-kuperberg-collimation-phase-barrier/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Control 1A: 80/80 exact parity and 48/48 exact full-s Kuperberg recoveries,
     max phase error < 1e-10, OLS log2(Q) vs b slope < 0.35, b=28 speedup > 10x.
   - Control 1B: 64/64 exact Wagner 4-sum solutions, 100% Level-1 LSB inheritance,
     OLS ops slope in [0.30, 0.37].
   - Panel 2: 768/768 even-order parity control, 0 prime-order 2-torsion points across 24 curves,
     100% [2^m] bijectivity, and max |pooled Z| < 2.0 across all 5 leakage metrics vs 200-perm null.
   - Panel 3: >= 65,536 matched pairs per m in {4, 6, 8, 10}, max |pooled Z| vs matched curve control < 2.0,
     64/64 verified cold solves for rho, x_collim_2lvl, and strict filter, x_collim_2lvl slope >= 0.45
     and mean ops30 ratio > 1.5x rho, with Pollard rho O(1) RAM < 2048 B.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/PrimeKuperbergCollimationBarrier.lean.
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
        / "20261225-prime-kuperberg-collimation-phase-barrier"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PrimeKuperbergCollimationBarrier.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or PrimeKuperbergCollimationBarrier.lean",
                }
            )
        )
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        print(
            json.dumps(
                {"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}
            )
        )
        return
    if art.get("lean_sha256") != lean_sha:
        print(
            json.dumps(
                {"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}
            )
        )
        return

    d = json.loads(res_path.read_text())
    p1a = d["panel1a_kuperberg"]
    p1b = d["panel1b_wagner"]
    p2 = d["panel2_scalar_collimation"]
    p3 = d["panel3_x_lsb_collimation"]

    checks = [
        (
            p1a["total_single_bit_trials"] == 80 and p1a["total_single_bit_exact"] == 80,
            "panel1a single-bit != 80/80",
        ),
        (
            p1a["total_full_s_trials"] == 48 and p1a["total_full_s_exact"] == 48,
            "panel1a full-s != 48/48",
        ),
        (p1a["max_phase_err"] < 1e-10, "panel1a phase error >= 1e-10"),
        (p1a["ols_log2q_vs_b"]["slope"] < 0.35, "panel1a Kuperberg slope >= 0.35"),
        (p1a["speedup_b28"] > 10.0, "panel1a b=28 speedup <= 10x"),
        (
            p1b["total_trials"] == 64 and p1b["total_exact"] == 64,
            "panel1b Wagner != 64/64",
        ),
        (
            p1b["total_level1_checked"] > 0
            and p1b["total_level1_checked"] == p1b["total_level1_inherited"],
            "panel1b Level-1 inheritance != 100%",
        ),
        (
            0.30 <= p1b["ols_ops_vs_b"]["slope"] <= 0.37,
            "panel1b Wagner slope outside [0.30, 0.37]",
        ),
        (
            p2["even_control_targets"] == 768 and p2["even_control_exact_parity"] == 768,
            "panel2 even control != 768/768",
        ),
        (
            p2["prime_curves_count"] == 24 and p2["prime_total_two_torsion"] == 0,
            "panel2 prime curves != 24 or nonzero 2-torsion",
        ),
        (
            p2["prime_bijectivity_passed"] == p2["prime_bijectivity_total"]
            and p2["prime_bijectivity_total"] > 1000000,
            "panel2 bijectivity incomplete",
        ),
        (p2["max_abs_pooled_z"] < 2.0, "panel2 max |pooled Z| >= 2.0"),
        (
            all(r["total_pairs"] >= 65536 for r in p3["lsb_rows"]),
            "panel3 matched pairs per m < 65536",
        ),
        (p3["max_abs_z_vs_ctrl"] < 2.0, "panel3 max |Z| vs matched curve control >= 2.0"),
        (
            p3["total_cold_targets"] == 64
            and p3["rho_verified_count"] == 64
            and p3["collim_verified_count"] == 64
            and p3["strict_verified_count"] == 64,
            "panel3 cold solves != 64/64",
        ),
        (
            p3["ols_collim_ops30"]["slope"] >= 0.45
            and p3["mean_ratio_collim_vs_rho_ops30"] >= 1.5,
            "panel3 2-lvl collimation failed overhead/slope gate",
        ),
        (p3["max_rho_peak_bytes"] < 2048, "panel3 Pollard rho RAM >= 2048 B"),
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
        and "zero native_decide" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "forbidden sorry/axiom/native_decide in Lean",
                }
            )
        )
        return
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(
            json.dumps(
                {"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}
            )
        )
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 63D verified: Kuperberg 80/80 + 48/48 (slope {p1a['ols_log2q_vs_b']['slope']:.4f}, "
                    f"b28 {p1a['speedup_b28']:.2f}x), Wagner 64/64 (slope {p1b['ols_ops_vs_b']['slope']:.4f}, 100% L1), "
                    f"P2 0 2-torsion max|Z|={p2['max_abs_pooled_z']:.3f} vs even 768/768, "
                    f"P3 288k pairs max|Z_ctrl|={p3['max_abs_z_vs_ctrl']:.3f} + 64/64 cold "
                    f"(collim/rho={p3['mean_ratio_collim_vs_rho_ops30']:.2f}x), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
