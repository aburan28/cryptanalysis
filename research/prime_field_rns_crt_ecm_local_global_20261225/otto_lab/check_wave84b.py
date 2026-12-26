"""Pinned Otto certificate checker for Wave 84B (PRIME-CHINESE-REMAINDER-RNS-ECM-LOCAL-GLOBAL-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-rns-crt-ecm-local-global/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - P1: 24/24 composite factorizations verified, ECM OLS slope < 0.35 << 0.50,
     balanced ECM slope < 0.35 vs balanced TD slope in [0.45, 0.55].
   - P2: 24/24 E(Z/MZ) CRT-split and 24/24 unsplit verified, CRT slope < 0.25 << 0.50,
     max speedup > 100x.
   - P3: > 100,000 prime-field ECM sweep ops with 0 nontrivial gcd splits,
     naive mod-q curve violation rate > 0.90 across 28,000 points,
     CRT-repaired lifts (28,000 valid dlogs) with AUC in [0.493, 0.507],
     MI_bc <= 0.0002 bits, and 0/28 cold CRT reconstructions.
   - P4: 112/112 native F_p and 112/112 4-prime Garner RNS W=16 <-1>-rho verified,
     112/112 exact 1.0000x group-op parity, fmul overhead > 3.0x, wall overhead > 3.0x.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/RnsCrtEcmLocalGlobalWall.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-rns-crt-ecm-local-global" / "results.json"
    lean_path = study_dir / "lean" / "RnsCrtEcmLocalGlobalWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or RnsCrtEcmLocalGlobalWall.lean"}))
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
        (p1["total_composites"] == 24 and p1["verified_factorizations"] == 24, "P1 factorizations != 24/24"),
        (p1["ecm_ops_ols"]["slope"] < 0.35, "P1 ECM OLS slope >= 0.35"),
        (p1["balanced_ecm_ops_ols"]["slope"] < 0.35, "P1 balanced ECM slope >= 0.35"),
        (0.45 <= p1["balanced_td_ops_ols"]["slope"] <= 0.55, "P1 balanced TD slope outside [0.45, 0.55]"),
        (p2["total_curves"] == 24 and p2["crt_verified"] == 24 and p2["unsplit_verified"] == 24, "P2 E(Z/MZ) != 24/24"),
        (p2["crt_ops_ols"]["slope"] < 0.25, "P2 CRT-split OLS slope >= 0.25"),
        (p2["max_speedup_ops"] > 100.0, "P2 max speedup <= 100x"),
        (p3["total_curves"] == 28 and p3["total_curve_q_pairs"] == 280, "P3 curve/pair count mismatch"),
        (p3["total_ecm_sweep_group_ops"] > 100000 and p3["total_nontrivial_gcd_splits"] == 0, "P3A sweep rigidity failed"),
        (p3["total_naive_points"] == 28000 and p3["naive_violation_rate"] > 0.90, "P3B naive violation rate <= 90%"),
        (p3["total_crt_lift_dlogs"] == 28000 and p3["crt_lift_mod_p_preserved"] == 28000 and p3["crt_lift_mod_q_on_curve"] == 28000, "P3B CRT lift verification != 28000"),
        (0.493 <= p3["auc_half_split"] <= 0.507, "P3B AUC half_split outside [0.493, 0.507]"),
        (0.493 <= p3["auc_parity"] <= 0.507, "P3B AUC parity outside [0.493, 0.507]"),
        (p3["mi_bc_parity_bits"] <= 0.0002 and p3["mi_bc_mod4_bits"] <= 0.0002, "P3B MI_bc > 0.0002 bits"),
        (p3["crt_probe_recoveries"] == 0, "P3B CRT probe recoveries != 0"),
        (p4["total_solves"] == 112 and p4["fp_verified"] == 112 and p4["rns_verified"] == 112, "P4 verified != 112/112"),
        (p4["exact_group_op_parity_solves"] == 112 and abs(p4["global_group_op_ratio"] - 1.0) < 1e-9, "P4 group-op parity != 1.0000x"),
        (p4["global_fmul_overhead_ratio"] > 3.0 and p4["global_wall_overhead_ratio"] > 3.0, "P4 RNS overhead <= 3.0x"),
        (p4["rns_crt_local_lift_recoveries"] == 0, "P4 CRT lift recoveries != 0"),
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
                    f"Wave 84B verified: P1 ECM 24/24 (slope {p1['ecm_ops_ols']['slope']:.4f} vs TD {p1['td_ops_ols']['slope']:.4f}), "
                    f"P2 E(Z/MZ) 24/24 (CRT slope {p2['crt_ops_ols']['slope']:.4f} vs unsplit {p2['unsplit_ops_ols']['slope']:.4f}, max {p2['max_speedup_ops']:.1f}x), "
                    f"P3 {p3['total_ecm_sweep_group_ops']} ops/0 splits, naive {p3['naive_violation_rate']*100:.2f}%, AUC {p3['auc_half_split']:.4f}, MI_bc {p3['mi_bc_parity_bits']:.6f}b, 0/28 rec, "
                    f"P4 112/112 RNS parity 1.0000x ({p4['global_fmul_overhead_ratio']:.2f}x fmul), "
                    f"P5 {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
