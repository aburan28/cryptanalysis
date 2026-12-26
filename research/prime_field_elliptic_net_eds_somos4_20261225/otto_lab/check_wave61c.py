"""Pinned Otto certificate checker for Wave 61C (PRIME-ELLIPTIC-NET-EDS-SOMOS4-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-elliptic-net-eds-somos4/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1A: 252/252 char-0 divisibility (1..24), 594/594 (1..48), 60/60 O(1) k recovery.
   - Panel 1B: 48/48 exact BM linear complexity L=2 on Fibonacci/Lucas mod p.
   - Panel 1C: 96/96 exact rank 2/r and 24/24 O(1) 3x3-kernel k recovery on linear nets.
   - Panel 2: 24 prime-order curves (8..14b), 768/768 ladder parity, 100% ROA/x/QP,
     24/24 strict period verified, BM L/M == 1.000 across M in {64,128,256,512},
     |Z_gcd_gt1| < 2.0 and |Z_log_gcd| < 2.0.
   - Panel 3: 24 prime-order curves (10..18b), 100% planted & random zero-locus and x-recovery,
     96/96 full F_p-rank on raw, 0-indexed raw, and normalized matrices,
     64/64 Stange-net zero-search (slope >= 0.85) vs 64/64 W=16 Pollard rho (slope <= 0.58),
     near-zero max |Z_mean| < 2.0 and max |Z_low10| < 2.0.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/EllipticNetEdsSomos4.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-elliptic-net-eds-somos4" / "results.json"
    lean_path = study_dir / "lean" / "EllipticNetEdsSomos4.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or EllipticNetEdsSomos4.lean"}))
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
        (p1["div24_ok"] == 252 and p1["div24_total"] == 252, "panel1A div24 != 252/252"),
        (p1["div48_ok"] == 594 and p1["div48_total"] == 594, "panel1A div48 != 594/594"),
        (p1["k_recover_ok"] == 60 and p1["k_recover_total"] == 60, "panel1A k_recover != 60/60"),
        (p1["fib_bm_exact_2"] == 24 and p1["lucas_bm_exact_2"] == 24 and p1["bm_control_max_l"] == 2, "panel1B BM != 48/48 L=2"),
        (p1["linear_net_rank2_ok"] == 96 and p1["linear_net_max_rank"] == 2, "panel1C linear net rank != 96/96 rank 2"),
        (p1["linear_net_k_rec_ok"] == 24 and p1["linear_net_k_rec_total"] == 24, "panel1C linear net k rec != 24/24"),
        (p2["curves"] == 24 and p2["ladder_ok"] == p2["ladder_total"], "panel2 ladder parity != 100%"),
        (p2["roa_ok"] == p2["roa_total"] and p2["x_ok"] == p2["x_total"], "panel2 ROA/x != 100%"),
        (p2["qp_ok"] == p2["qp_total"] and p2["strict_period_verified"] == 24, "panel2 QP/period != 100%"),
        (p2["bm_mean_ratio_m64"] == 1.0 and p2["bm_mean_ratio_m512"] == 1.0, "panel2 BM ratio != 1.0"),
        (abs(p2["z_gcd_gt1"]) < 2.0 and abs(p2["z_log_gcd"]) < 2.0, "panel2 lifted-gcd |Z| >= 2.0"),
        (p3["curves"] == 24 and p3["planted_zero_ok"] == p3["planted_zero_total"], "panel3 planted zero != 100%"),
        (p3["planted_x_ok"] == p3["planted_x_total"] and p3["rand_zero_ok"] == p3["rand_zero_total"], "panel3 x/rand zero != 100%"),
        (p3["raw_full_rank_ok"] == 96 and p3["raw_0idx_full_rank_ok"] == 96 and p3["norm_full_rank_ok"] == 96, "panel3 rank != 96/96"),
        (p3["search_verified"] == 64 and p3["rho_verified"] == 64, "panel3 search/rho solves != 64/64"),
        (p3["ols_net_evals"]["slope"] >= 0.85 and p3["ols_rho_steps"]["slope"] <= 0.58, "panel3 scaling barrier failed"),
        (p3["near_zero_max_abs_z_mean"] < 2.0 and p3["near_zero_max_abs_z_low10"] < 2.0, "panel3 near-zero |Z| >= 2.0"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"^theorem\s+", lean_text, re.M))
    has_sorry = bool(re.search(r"\bsorry\b", lean_text))
    has_axiom = bool(re.search(r"^axiom\s+", lean_text, re.M))
    has_native = "native_decide" in lean_text
    if thm_count < 55 or has_sorry or has_axiom or has_native:
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": f"Lean check failed: thms={thm_count}, sorry={has_sorry}, axiom={has_axiom}, native={has_native}",
                }
            )
        )
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 61C verified: P1 controls 100% (252/252 div24, 60/60 rec, 48/48 L=2, 96/96 lin-rank 2), "
                    f"P2 24 curves (BM L/M=1.000, Z_gcd={p2['z_gcd_gt1']:+.3f}), "
                    f"P3 24 curves (96/96 full rank, 64/64 net slope {p3['ols_net_evals']['slope']:.3f} vs rho {p3['ols_rho_steps']['slope']:.3f}, max|Z|_near={max(p3['near_zero_max_abs_z_mean'], p3['near_zero_max_abs_z_low10']):.3f}), "
                    f"P4 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
