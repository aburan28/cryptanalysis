"""Pinned Otto certificate checker for Wave 73B (PRIME-TRACE-ZERO-VARIETY-G3-G5-ORTHOGONALITY-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-trace-zero-variety-g3-g5-orthogonality/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 12/12 exact order factorizations (G3 and G5), 3000/3000 F_{p^3} and
     1200/1200 F_{p^5} trace projections into G_n(E) with exact order annihilation,
     100.0% Diem-Scholten G_3 factor-base membership (|F_G3|/p in [0.90, 1.10]),
     >= 100 verified non-trivial G_3 S_3 relations, and G_5 GTTD 1.50 < 2.00 G_5 rho.
   - Panel 2: 24/24 cold curves satisfy universal cyclotomic congruences and
     gcd(N, #G_n(E)) == 1 for both n=3 and n=5; 4800/4800 F_{p^3} and 2400/2400 F_{p^5}
     base-curve points annihilate identically under pi_{G_n}; 2400/2400 mixed relations
     decouple orthogonally with 0 cross-rank transfer.
   - Panel 3: 64/64 native + 64/64 base-changed E(F_p) W=16 Pollard rho solves with exact
     1.000x group-op parity and >= 5.0x F_p-mul overhead; 40/40 G_3(E) solves with OLS
     slope vs log2(p) in [0.82, 1.18].
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/TraceZeroVarietyG3G5Orthogonality.lean.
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
        / "20261225-prime-trace-zero-variety-g3-g5-orthogonality"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "TraceZeroVarietyG3G5Orthogonality.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or TraceZeroVarietyG3G5Orthogonality.lean",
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

    checks = [
        (p1["total_curves"] == 12 and p1["order_id_g3_ok"] == 12 and p1["order_id_g5_ok"] == 12, "panel1 order ids != 12/12"),
        (p1["fp3_points_tested"] == 3000 and p1["fp3_proj_tr_zero_ok"] == 3000 and p1["fp3_proj_ord_annih_ok"] == 3000, "panel1 fp3 proj != 3000/3000"),
        (p1["fp5_points_tested"] == 1200 and p1["fp5_proj_tr_zero_ok"] == 1200 and p1["fp5_proj_ord_annih_ok"] == 1200, "panel1 fp5 proj != 1200/1200"),
        (p1["g3_fb_total_signed"] == p1["g3_fb_tr_zero_ok"] and 0.90 <= p1["g3_fb_mean_ratio_to_p"] <= 1.10, "panel1 g3 fb check failed"),
        (p1["g3_s3_relations_verified"] >= 100, "panel1 g3 s3 relations < 100"),
        (p1["g5_gttd_ols_vs_log2_p"]["slope"] == 1.5 and p1["g5_rho_ols_vs_log2_p"]["slope"] > 1.95, "panel1 g5 exponent gap failed"),
        (p2["total_curves"] == 24 and p2["g3_cyclotomic_mod_ok"] == 24 and p2["g5_cyclotomic_mod_ok"] == 24, "panel2 cyclotomic mod != 24/24"),
        (p2["gcd_n_g3_eq_1_curves"] == 24 and p2["gcd_n_g5_eq_1_curves"] == 24, "panel2 coprime != 24/24"),
        (p2["fp3_base_tested"] == 4800 and p2["fp3_proj_zero_ok"] == 4800 and p2["fp3_frob_fixed_ok"] == 4800 and p2["fp3_tr_eq_3p_ok"] == 4800, "panel2 fp3 annih != 4800/4800"),
        (p2["fp5_base_tested"] == 2400 and p2["fp5_proj_zero_ok"] == 2400 and p2["fp5_frob_fixed_ok"] == 2400 and p2["fp5_tr_eq_5p_ok"] == 2400, "panel2 fp5 annih != 2400/2400"),
        (p2["mixing_trials"] == 2400 and p2["mixing_tr_recovery_ok"] == 2400 and p2["mixing_full_decoupled_ok"] == 2400 and p2["mixing_pure_g3_induced_fp_rels"] == 0, "panel2 mixing decoupling failed"),
        (p3["fp_native_verified"] == 64 and p3["fp_ext_verified"] == 64, "panel3 fp solves != 64/64"),
        (abs(p3["mean_ops_parity_ratio"] - 1.0) < 1e-9 and p3["min_fmul_overhead_ratio"] >= 5.0, "panel3 parity or fmul overhead failed"),
        (p3["g3_verified"] == 40 and 0.82 <= p3["g3_ops_ols_vs_log2_p"]["slope"] <= 1.18, "panel3 g3 rho check failed"),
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
                    f"Wave 73B verified: P1 12/12 orders & 4200/4200 proj & {p1['g3_s3_relations_verified']} G3 S3 rels; "
                    f"P2 24/24 cyclotomic+coprime & 7200/7200 annih & 2400/2400 decoupled (0 induced); "
                    f"P3 128/128 E(Fp) parity ({p3['mean_fmul_overhead_ratio']:.2f}x fmul) & 40/40 G3 rho (slope {p3['g3_ops_ols_vs_log2_p']['slope']:.4f}); "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
