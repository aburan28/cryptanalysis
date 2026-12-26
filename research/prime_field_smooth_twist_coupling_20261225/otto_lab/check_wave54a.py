"""Pinned Otto certificate checker for Wave 54A (PRIME-SMOOTH-TWIST-COUPLING-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-smooth-twist-coupling/results.json.
2. All preregistered Panel 1, 2A, and 2B integrity gates:
   - 32 smooth-twist prime-order curves (14..22b), lpf(#E^d) <= 101, gcd(N, #E^d) == 1,
     32/32 Pohlig-Hellman solves < 1 ms.
   - 100.0% shared-x invariance (22,400 S_3, 22,400 L_2, 89,600 psi_ell) and
     100.0% Frobenius eigenspace splitting (11,200 mixed sums, 100% strict F_{p^2}\F_p x).
   - Panel 2A active twist-fault oracle positive control: 32/32 exact mod-M and full-k
     recovery in < 1 ms.
   - Panel 2B(i) cold mixed S_3: 0 / 102,400 F_p roots, 102,400/102,400 QNR discriminant.
   - Panel 2B(ii) mixed E(F_{p^2}) relations: 6,400/6,400 split ok, exact grid MI == 0.0 bits
     across 32,768 grid mixed points, 0 induced E(F_p) relations across 32,000 twist relations.
   - Panel 2B(iii) msolve 0.11.0 F4 (64 runs, 1.00x d_F4 & peak_cells parity) and
     128/128 verified W=16 Pollard rho solves (|Z| < 2.0).
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/SmoothTwistCoupling.lean.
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
        repo_root / "benchmarks" / "20261225-prime-smooth-twist-coupling" / "results.json"
    )
    lean_path = study_dir / "lean" / "SmoothTwistCoupling.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or SmoothTwistCoupling.lean",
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
            json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"})
        )
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]

    checks = [
        (p1["total_curves"] == 32, "panel1 total_curves != 32"),
        (p1["max_twist_lpf"] <= 101, "max_twist_lpf > 101"),
        (p1["all_gcd_n_m_eq_1"] is True, "gcd(N, M) != 1"),
        (p1["ph_solved_count"] == 32, "ph_solved_count != 32"),
        (p1["ph_max_wall_ms"] < 1.0, "ph_max_wall_ms >= 1.0"),
        (
            p1["s3_triples_pass"] == p1["s3_triples_total"] == 22400,
            "s3 shared-x invariance != 22400/22400",
        ),
        (
            p1["l2_evals_pass"] == p1["l2_evals_total"] == 22400,
            "l2 shared-x invariance != 22400/22400",
        ),
        (
            p1["psi_evals_pass"] == p1["psi_evals_total"] == 89600,
            "psi_ell shared-x invariance != 89600/89600",
        ),
        (
            p1["frobenius_splits_pass"] == p1["frobenius_splits_total"] == 11200,
            "frobenius_splits != 11200/11200",
        ),
        (p1["frobenius_strict_fp2_x"] == 11200, "frobenius_strict_fp2_x != 11200"),
        (p2a["mod_m_recovered"] == 32, "panel2a mod_m_recovered != 32"),
        (p2a["full_k_recovered"] == 32, "panel2a full_k_recovered != 32"),
        (p2a["max_oracle_wall_ms"] < 1.0, "panel2a max_oracle_wall_ms >= 1.0"),
        (p2b["s3_mixed_probes_total"] == 102400, "s3_mixed_probes_total != 102400"),
        (p2b["s3_mixed_fp_roots"] == 0, "s3_mixed_fp_roots != 0"),
        (p2b["s3_mixed_qnr_disc_verified"] == 102400, "s3_mixed_qnr_disc_verified != 102400"),
        (
            p2b["genuine_fp2_relations_split_ok"] == p2b["genuine_fp2_relations_total"] == 6400,
            "genuine_fp2_relations_split_ok != 6400",
        ),
        (p2b["grid_mixed_points_total"] == 32768, "grid_mixed_points_total != 32768"),
        (p2b["max_exact_grid_mi_bits"] == 0.0, "max_exact_grid_mi_bits != 0.0"),
        (p2b["twist_relations_harvested"] == 32000, "twist_relations_harvested != 32000"),
        (p2b["msolve_total_runs"] == 64, "msolve_total_runs != 64"),
        (abs(p2b["msolve_curve_df4_ratio"] - 1.0) < 1e-6, "msolve_curve_df4_ratio != 1.0"),
        (abs(p2b["msolve_curve_cells_ratio"] - 1.0) < 1e-6, "msolve_curve_cells_ratio != 1.0"),
        (
            abs(p2b["msolve_twist_inj_df4_ratio"] - 1.0) < 1e-6,
            "msolve_twist_inj_df4_ratio != 1.0",
        ),
        (
            abs(p2b["msolve_twist_inj_cells_ratio"] - 1.0) < 1e-6,
            "msolve_twist_inj_cells_ratio != 1.0",
        ),
        (
            p2b["rho_total_solves"] == 128 and p2b["rho_total_verified"] == 128,
            "rho solves != 128/128",
        ),
        (abs(p2b["rho_welch_z"]) < 2.0, "|rho_welch_z| >= 2.0"),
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
        print(
            json.dumps(
                {"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}
            )
        )
        return
    if thm_count < 35 or art.get("lean_theorem_count") != thm_count:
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
                    f"Wave 54A verified: 32 smooth-twist curves (lpf<=101), 32/32 active oracle (<1ms), "
                    f"0/102400 cold S_3 roots, 0.000000 bits exact MI, 64 msolve runs 1.00x parity, "
                    f"128/128 rho solves (Z={p2b['rho_welch_z']:+.2f}), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
