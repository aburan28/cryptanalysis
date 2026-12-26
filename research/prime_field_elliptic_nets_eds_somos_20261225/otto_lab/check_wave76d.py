"""Pinned Otto certificate checker for Wave 76D (PRIME-ELLIPTIC-NETS-EDS-SOMOS-RECURRENCE-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-elliptic-nets-eds-somos/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 100% W_k parity (10240/10240), Ward bilinear (4096/4096), full rank-of-apparition
     (20/20) & boundary (32/32), quasi-periodicity (8192/8192), char-0 Z-EDS Ward (1050/1050)
     and divisibility (372/372).
   - Panel 2: 100% Stange 2D net identities (1024/1024), Tate bilinearity (128/128), non-degeneracy
     (16/16), live k=2 MOV recoveries (32/32), and O(log N) pairing fmul slope < 0.15.
   - Panel 3: BM L_BM/(n/2) in [0.99, 1.01] at all 4 lengths vs LFSR-8 exact 32/32; Hankel full
     rank 192/192 vs LFSR-8 96/96; 100% 2D net zero-equivalence (47392/47392 grid + 512/512
     planted); zero statistical leakage (pooled AUC in [0.49, 0.51], max|Z| < 2.5, mean MI < 0.002)
     vs planted control (AUC == 1.0, Z > 30).
   - Panel 4: 100% verified 12b..18b solves (112/112 rho, 28/28 bsgs, 28/28 scan), rho RAM < 2048 B,
     bsgs 18b fmul > 2.0x rho, scan 18b fmul > 100x rho and slope > 0.90.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/PrimeEllipticNetsEdsSomos.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-elliptic-nets-eds-somos" / "results.json"
    lean_path = study_dir / "lean" / "PrimeEllipticNetsEdsSomos.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or PrimeEllipticNetsEdsSomos.lean"}))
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
    p1 = d["panel1_eds_controls"]
    p2 = d["panel2_k2_stange_mov"]
    p3 = d["panel3_cold_bm_hankel_net2d"]
    p4 = d["panel4_e2e_ecdlp"]

    checks = [
        (p1["index_passed"] == p1["index_checks"] == 10240, "p1 index parity != 10240/10240"),
        (p1["ward_passed"] == p1["ward_checks"] == 4096, "p1 ward parity != 4096/4096"),
        (p1["full_rank_passed"] == p1["full_rank_curves"] == 20, "p1 full rank != 20/20"),
        (p1["boundary_rank_passed"] == p1["boundary_rank_curves"] == 32, "p1 boundary rank != 32/32"),
        (p1["quasi_passed"] == p1["quasi_checks"] == 8192, "p1 quasi != 8192/8192"),
        (p1["char0_total_ward_passed"] == p1["char0_total_ward_checks"] == 1050, "p1 char0 ward != 1050/1050"),
        (p1["char0_total_div_passed"] == p1["char0_total_div_pairs"] == 372, "p1 char0 div != 372/372"),
        (p2["net2d_id_passed"] == p2["net2d_id_checks"] == 1024, "p2 net2d ids != 1024/1024"),
        (p2["nondeg_passed"] == p2["nondeg_checks"] == 16, "p2 nondeg != 16/16"),
        (p2["bilin_passed"] == p2["bilin_checks"] == 128, "p2 bilin != 128/128"),
        (p2["mov_verified"] == p2["mov_solves"] == 32, "p2 mov != 32/32"),
        (p2["ols_pairing_fmul"]["slope"] < 0.15, "p2 pairing fmul slope >= 0.15"),
        (all(0.99 <= r["eds_w_mean_ratio"] <= 1.01 and 0.99 <= r["eds_ratio_mean_ratio"] <= 1.01 and r["lfsr_exact_count"] == 32 for r in p3["bm_summary"]), "p3 bm saturation failed"),
        (p3["hankel_cold_full_rank"] == p3["hankel_cold_total"] == 192, "p3 hankel != 192/192"),
        (p3["zeq_grid_matched"] == p3["zeq_grid_total"] == 47392, "p3 zeq grid != 47392/47392"),
        (p3["zeq_planted_matched"] == p3["zeq_planted_total"] == 512, "p3 zeq planted != 512/512"),
        (0.49 <= p3["leakage_mean_auc"] <= 0.51, "p3 pooled AUC outside [0.49, 0.51]"),
        (p3["leakage_max_abs_z"] < 2.5, "p3 leakage max|Z| >= 2.5"),
        (p3["leakage_mean_mi_bc_bits"] < 0.002, "p3 mean MI >= 0.002"),
        (p3["planted_control"]["auc"] == 1.0 and p3["planted_control"]["z_auc"] > 30.0, "p3 planted control weak"),
        (p4["rho_verified"] == p4["rho_solves"] == 112, "p4 rho != 112/112"),
        (p4["bsgs_verified"] == p4["bsgs_solves"] == 28, "p4 bsgs != 28/28"),
        (p4["scan_verified"] == p4["scan_solves"] == 28, "p4 scan != 28/28"),
        (p4["max_rho_peak_bytes"] < 2048, "p4 rho RAM >= 2048 B"),
        (p4["bits18_bsgs_over_rho_fmul"] > 2.0, "p4 bsgs 18b overhead <= 2.0x"),
        (p4["bits18_scan_over_rho_fmul"] > 100.0 and p4["ols_fmul"]["eds_zero_scan"]["slope"] > 0.90, "p4 scan scaling failed"),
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
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 76D verified: P1 10240/10240 EDS + 372/372 char-0 Z-div; "
                    f"P2 128/128 Tate bilin + 32/32 k=2 MOV (pair slope {p2['ols_pairing_fmul']['slope']:.4f}); "
                    f"P3 192/192 Hankel + 47392/47392 zeq + 512/512 planted + AUC {p3['leakage_mean_auc']:.4f} (max|Z| {p3['leakage_max_abs_z']:.2f}); "
                    f"P4 168/168 solves (BSGS {p4['bits18_bsgs_over_rho_fmul']:.2f}x, Scan {p4['bits18_scan_over_rho_fmul']:.1f}x @18b); "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
