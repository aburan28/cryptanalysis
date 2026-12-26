"""Pinned Otto certificate checker for Wave 107A
(PRIME-RESIDUE-NUMBER-SYSTEM-CRT-GARNER-DECOMPOSITION-EC-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-rns-crt-garner-decomposition-ec/results.json.
2. All 5 preregistered panel integrity gates:
   - Panel 1: 24/24 smooth-order Pohlig-Hellman + Garner CRT verified solves (q_max <= 37),
     24/24 full-order Pollard rho verified, PH OLS slope < 0.25, strong speedup at 20b.
   - Panel 2: 24,000/24,000 exact RNS/Garner field add/sub/mul parity and 2,400/2,400 exact
     E(F_p) point-add/scalar-mul parity across 24 primes (12..18b).
   - Panel 3A: 420/420 gcd(N, q) = 1 and bijection verified (0/28 CRT quotients, 0/28 PH splits),
     28,000 targets with 0/28 leaking curves, ROC-AUC near 0.50, max |Z| < 3.5.
   - Panel 3B: 28/28 cold curves suffer > 90% naive lift homomorphism mismatch across 28,000
     targets, 0/28 curves admit CRT-lift solves.
   - Panel 4: 112/112 verified native & exact RNS/Garner W=16 negation Pollard rho solves,
     112/112 exact step parity (1.000000x, Welch Z = 0.0000), OLS in [0.42, 0.58], RAM < 1024 B,
     wall overhead > 1.0x, 0/28 cold sub-rho solves.
3. Exact SHA-256, >= 165 public constructive theorems, and zero sorry/axiom/native_decide
   in lean/RnsCrtGarnerDecompositionEcWall.lean.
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
        / "20261225-prime-rns-crt-garner-decomposition-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "RnsCrtGarnerDecompositionEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or RnsCrtGarnerDecompositionEcWall.lean",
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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["total_curves"] == 24 and p1["ph_verified"] == 24 and p1["rho_verified"] == 24, "panel1 != 24/24"),
        (p1["ph_ols_ops"]["slope"] < 0.25 and p1["speedup_20b_steps"] > 5.0, "panel1 PH sub-rho/speedup failed"),
        (p2["total_primes"] == 24 and p2["total_field_pairs"] == 24000, "panel2 counts mismatch"),
        (p2["field_add_exact"] == 24000 and p2["field_sub_exact"] == 24000 and p2["field_mul_exact"] == 24000, "panel2 field parity != 24000/24000"),
        (p2["total_ec_ops"] == 2400 and p2["ec_ops_exact"] == 2400, "panel2 EC parity != 2400/2400"),
        (p3a["total_curves"] == 28 and p3a["total_order_pairs"] == 420 and p3a["coprime_pairs"] == 420, "panel3a coprime != 420/420"),
        (p3a["bijection_verified_pairs"] == 420 and p3a["nontrivial_crt_quotients"] == 0 and p3a["pohlig_hellman_splits"] == 0, "panel3a quotient/split check failed"),
        (p3a["total_targets"] == 28000 and p3a["leaking_curves"] == 0, "panel3a targets/leaks failed"),
        (abs(p3a["mean_roc_auc_x"] - 0.5) < 0.01 and abs(p3a["mean_roc_auc_y"] - 0.5) < 0.01, "panel3a ROC-AUC outside 0.50 +/- 0.01"),
        (p3a["max_abs_z_pooled"] < 3.5 and p3a["max_abs_z_curve_pooled"] < 3.5, "panel3a max |Z| >= 3.5"),
        (p3b["total_curves"] == 28 and p3b["total_targets"] == 28000, "panel3b counts mismatch"),
        (p3b["curves_above_90pct_mismatch"] == 28 and p3b["crt_lift_solvable_curves"] == 0, "panel3b breakdown != 28/28"),
        (p3b["mean_hom_mismatch_rate"] > 0.90 and p3b["min_curve_mismatch_rate"] > 0.90, "panel3b mismatch <= 90%"),
        (p4["total_targets"] == 112 and p4["native_verified"] == 112 and p4["rns_verified"] == 112, "panel4 != 112/112"),
        (p4["exact_step_parity"] == 112 and abs(p4["step_ratio"] - 1.0) < 1e-9 and abs(p4["welch_z"]) < 1e-9, "panel4 step parity broken"),
        (0.42 <= p4["native_ols_steps"]["slope"] <= 0.58, "panel4 rho OLS slope outside [0.42, 0.58]"),
        (p4["native_max_bytes"] < 1024 and p4["rns_max_bytes"] < 1024, "panel4 RAM >= 1024 B"),
        (p4["wall_overhead_ratio"] > 1.0 and p4["cold_sub_rho_solves"] == 0, "panel4 overhead/sub-rho check failed"),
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
        and "zero sorry" not in ln
        and "zero custom axioms" not in ln
        and "zero native_decide" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 165 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 107A verified: P1 24/24 smooth PH+Garner (OLS {p1['ph_ols_ops']['slope']:.4f}, "
                    f"20b {p1['speedup_20b_steps']:.2f}x ops), P2 24000/24000 field & 2400/2400 EC RNS parity, "
                    f"P3A 420/420 gcd=1 & 0/28 leaking (max|Z|_pooled={p3a['max_abs_z_pooled']:.3f}), "
                    f"P3B 28/28 >90% lift breakdown (mean {p3b['mean_hom_mismatch_rate']*100:.2f}%, 0/28 solves), "
                    f"P4 112/112 exact 1.000000x step parity (Welch Z=0.0000, {p4['wall_overhead_ratio']:.2f}x wall, "
                    f"{p4['native_max_bytes']}B/{p4['rns_max_bytes']}B RAM), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
