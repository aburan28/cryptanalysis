"""Pinned Otto certificate checker for Wave 69C (PRIME-QUADRATIC-TWIST-FROBENIUS-ORTHOGONALITY-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-quadratic-twist-frobenius-orthogonality/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Control 1A: 16 smooth-twist curves (16..28b), 64/64 verified [k_rec]G == Q active
     x-only CRT recoveries and 64/64 matched cold rho solves, speedup > 10x @24b and > 50x @28b.
   - Control 1B: 16 strictly twist-prime curves (16..28b), 64/64 verified [k_rec]G == Q
     invalid-curve B'-variation recoveries and 64/64 cold rho solves, speedup > 10x @24b and > 50x @28b.
   - Panel 2A: 32 prime-order curves (16 smooth-twist + 16 twist-prime, 14..22b), 32/32 exact
     #E+#E^d==2(p+1), #E(F_{p^2})==#E*#E^d, gcd(N,M)==1; 8,192/8,192 psi on-curve, inverse,
     homomorphism, Frob(psi(P))==-psi(P), Tr(psi(P))==O, [#E]psi(P)==O, [#E^d]psi(P)!=O;
     8,192/8,192 twist Frob(T)==+T & [#E^d]T==O.
   - Panel 2B: 131,072/131,072 exact S_3 Galois parity, max |Z| < 2.0 across E-root split,
     Legendre mean, and m=2 relation density between smooth-twist and twist-prime cohorts.
   - Panel 3: 128/128 verified E(F_p) solves + 128/128 verified T_2=psi(E(F_p)) solves,
     smooth/prime ratio in [0.85, 1.15] with |Z| < 2.0, T_2 ops/fp ratio in [0.85, 1.15]
     with |Z| < 2.0, and exact T_2 F_p-mul overhead >= 3.0x (4.333x).
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/QuadraticTwistFrobeniusOrthogonality.lean.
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
        / "20261225-prime-quadratic-twist-frobenius-orthogonality"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "QuadraticTwistFrobeniusOrthogonality.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or QuadraticTwistFrobeniusOrthogonality.lean",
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
        (p1["c1a_curves"] == 16 and p1["c1a_total_trials"] == 64
         and p1["c1a_verified"] == 64 and p1["c1a_rho_verified"] == 64,
         "Control 1A trial/verification mismatch"),
        (p1["c1a_speedup_24b"] > 10.0 and p1["c1a_speedup_28b"] > 50.0,
         "Control 1A speedup gate failed"),
        (p1["c1b_curves"] == 16 and p1["c1b_total_trials"] == 64
         and p1["c1b_verified"] == 64 and p1["c1b_rho_verified"] == 64,
         "Control 1B trial/verification mismatch"),
        (p1["c1b_speedup_24b"] > 10.0 and p1["c1b_speedup_28b"] > 50.0,
         "Control 1B speedup gate failed"),
        (p2["total_curves"] == 32 and p2["smooth_twist_curves"] == 16 and p2["twist_prime_curves"] == 16,
         "Panel 2 curve cohort counts mismatch"),
        (p2["order_sum_ok"] == 32 and p2["ext_order_ok"] == 32 and p2["gcd_one_ok"] == 32,
         "Panel 2A order/coprimality identity mismatch"),
        (p2["points_checked"] == 8192 and p2["psi_on_curve_ok"] == 8192
         and p2["psi_inv_ok"] == 8192 and p2["pairs_checked"] == 8192 and p2["psi_hom_ok"] == 8192,
         "Panel 2A psi isomorphism mismatch"),
        (p2["frob_neg_ok"] == 8192 and p2["trace_zero_ok"] == 8192
         and p2["order_n_annihilates_ok"] == 8192 and p2["order_m_nonvanishing_ok"] == 8192,
         "Panel 2A Frobenius orthogonality mismatch"),
        (p2["twist_points_checked"] == 8192 and p2["twist_frob_pos_ok"] == 8192
         and p2["twist_order_m_ok"] == 8192,
         "Panel 2A twist Frobenius eigenspace mismatch"),
        (p2["s3_galois_parity_total"] == 131072 and p2["s3_galois_parity_exact"] == 131072,
         "Panel 2B S_3 Galois parity mismatch"),
        (p2["s3_max_abs_z"] < 2.0,
         "Panel 2B S_3 max |Z| >= 2.0"),
        (p3["fp_total_solves"] == 128 and p3["fp_verified_solves"] == 128
         and p3["t2_total_solves"] == 128 and p3["t2_verified_solves"] == 128,
         "Panel 3 verified solve counts mismatch"),
        (0.85 <= p3["ratio_smooth_over_prime"] <= 1.15 and abs(p3["z_smooth_vs_prime"]) < 2.0,
         "Panel 3 smooth-vs-prime parity gate failed"),
        (0.85 <= p3["ratio_t2_ops_over_fp"] <= 1.15 and abs(p3["z_t2_vs_fp_ops"]) < 2.0,
         "Panel 3 T_2-vs-Fp group-op parity gate failed"),
        (p3["t2_fmul_overhead"] >= 3.0 and p3["t2_wall_overhead"] > 1.0,
         "Panel 3 T_2 arithmetic overhead gate failed"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [ln for ln in lean_text.splitlines() if not ln.strip().startswith("--")]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden token in Lean file"}))
        return
    if thm_count < 65 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"Lean theorem count mismatch: {thm_count}"}))
        return

    detail = (
        f"Wave 69C verified: C1A 64/64 ({p1['c1a_speedup_28b']:.1f}x @28b), "
        f"C1B 64/64 ({p1['c1b_speedup_28b']:.1f}x @28b), "
        f"P2A 32/32 orders & 8192/8192 Frob(psi)=-psi / Tr(psi)=O / [M]psi!=O, "
        f"P2B 131072/131072 S_3 Galois parity (max|Z|={p2['s3_max_abs_z']:.3f}), "
        f"P3 128/128 Fp ({p3['ratio_smooth_over_prime']:.3f}x, Z={p3['z_smooth_vs_prime']:+.3f}) & "
        f"128/128 T_2 ({p3['t2_fmul_overhead']:.2f}x fmul, {p3['t2_wall_overhead']:.2f}x wall), "
        f"{thm_count} Lean 4 theorems (0 sorry)"
    )
    print(json.dumps({"status": "accept", "detail": detail}))


if __name__ == "__main__":
    main()
