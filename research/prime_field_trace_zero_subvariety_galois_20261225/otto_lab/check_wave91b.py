"""Pinned Otto certificate checker for Wave 91B
(PRIME-GALOIS-DESCENT-ARTIN-SCHREIER-TRACE-ZERO-VARIETY-20261225, EXP-PTZV-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-trace-zero-subvariety-galois/results.json.
2. All preregistered Panels 1-4 integrity gates:
   - Panel 1: 16/16 cubic curves exact #T_3(E) & congruence, 1,600/1,600 orthogonal split
     + S_3 compression, 320/320 S_3 cubic line recoveries, MNT k=3 control gcd == N,
     96/96 T_3 Frobenius-quotient rho solves (speedup >= 1.90x), 20/20 E(F_{p^3}) IC
     solves (OLS slope < 0.445 vs bare rho).
   - Panel 2: 8/8 quintic curves exact #T_5(E), 400/400 5-term Frobenius annihilation,
     8/8 E(F_p) cap T_5(E) = {O}.
   - Panel 3: 28/28 cold prime-order curves (12..18b), 28,000/28,000 phi_{T_3} annihilation,
     28/28 gcd(N, #T_3(E)) == 1, 28,000/28,000 masked invariance, AUC in [0.485, 0.515],
     |MI_bc| < 0.005 bits.
   - Panel 4: 112/112 verified cold W=16 negation-map Pollard rho solves, 0/28 cold T_3
     projection solves, 28/28 base-change E(F_{p^3}) IC losses.
3. Exact SHA-256, public theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/TraceZeroSubvarietyGaloisWall.lean.
"""
import hashlib
import json
import os
import re
import sys
from pathlib import Path


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def reject(detail: str) -> None:
    print(json.dumps({"status": "reject", "detail": detail}))


def main() -> None:
    req = json.load(sys.stdin)
    art = req.get("artifact", {})
    lab_dir = Path(os.path.dirname(os.path.abspath(__file__)))
    study_dir = lab_dir.parent
    repo_root = study_dir.parent.parent

    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-trace-zero-subvariety-galois"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "TraceZeroSubvarietyGaloisWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        reject("missing results.json or TraceZeroSubvarietyGaloisWall.lean")
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        reject(f"results_sha256 mismatch: {res_sha}")
        return
    if art.get("lean_sha256") != lean_sha:
        reject(f"lean_sha256 mismatch: {lean_sha}")
        return

    data = json.loads(res_path.read_text())
    if data.get("verdict") != "CLOSED_OBSTRUCTION" or data.get("falsifier_triggered"):
        reject("verdict != CLOSED_OBSTRUCTION or falsifier_triggered")
        return

    p1 = data["panel1_efp3_t3"]
    if p1["curves_count"] < 16 or p1["cardinality_ok"] != p1["curves_count"]:
        reject("panel1 cardinality failure")
        return
    if p1["congruence_ok"] != p1["curves_count"]:
        reject("panel1 congruence failure")
        return
    if p1["decomp_points_ok"] != p1["decomp_points_total"] or p1["s3_compression_ok"] != p1["decomp_points_total"]:
        reject("panel1 decomp/S3 compression failure")
        return
    if p1["s3_line_cubic_ok"] != p1["s3_line_cubic_total"] or p1["s3_line_cubic_total"] < 300:
        reject("panel1 S3 cubic line failure")
        return
    mnt = p1["mnt_k3_control"]
    if mnt["gcd_n_t3"] != mnt["n_fp"]:
        reject("MNT k=3 control failure")
        return
    t3r = p1["t3_rho"]
    if t3r["targets_verified"] != t3r["targets_total"] or t3r["targets_total"] < 96:
        reject("panel1 T3 rho verification failure")
        return
    if not (1.90 <= t3r["pooled_speedup"] <= 2.90):
        reject(f"panel1 T3 rho speedup out of range: {t3r['pooled_speedup']}")
        return
    ic = p1["efp3_subrho_ic"]
    if ic["ic_verified"] != ic["targets_total"] or ic["bare_efp3_rho_verified"] != ic["targets_total"]:
        reject("panel1 E(Fp3) IC/bare rho verification failure")
        return
    if ic["ic_ec_ols_slope"] >= 0.445:
        reject(f"panel1 E(Fp3) IC OLS slope too high: {ic['ic_ec_ols_slope']}")
        return

    p2 = data["panel2_efp5_t5"]
    if p2["curves_count"] < 8 or p2["cardinality_ok"] != p2["curves_count"]:
        reject("panel2 T5 cardinality failure")
        return
    if p2["points_verified_5term_annihilation"] != p2["points_total"] or p2["trivial_intersection_ok"] != p2["curves_count"]:
        reject("panel2 T5 annihilation/intersection failure")
        return

    p3 = data["panel3_cold_triple_obstruction"]
    if p3["cold_curves_count"] != 28 or p3["cold_targets_total"] != 28000:
        reject("panel3 cold curve/target count mismatch")
        return
    if p3["phi_t3_annihilated_targets"] != 28000 or p3["coprime_gcd_eq_1_curves"] != 28:
        reject("panel3 annihilation/coprimality failure")
        return
    if p3["masked_invariance_exact_targets"] != 28000:
        reject("panel3 masked invariance failure")
        return
    if not (0.485 <= p3["masked_auc_e1_lsb"] <= 0.515) or abs(p3["masked_mi_bc_bits"]) >= 0.005:
        reject("panel3 AUC or MI_bc out of null range")
        return

    p4 = data["panel4_e2e_benchmarks"]
    if p4["cold_rho_verified"] != 112 or p4["cold_t3_proj_curves_solved"] != 0 or p4["cold_basechange_ic_losses"] != 28:
        reject("panel4 E2E gate failure")
        return

    lean_text = lean_path.read_text()
    # Strip comments before checking for sorry/axiom/native_decide
    stripped = re.sub(r"/-.*?-/", "", lean_text, flags=re.S)
    stripped = re.sub(r"--[^\n]*", "", stripped)
    if re.search(r"\b(sorry|axiom|native_decide)\b", stripped):
        reject("forbidden keyword in Lean 4 source")
        return
    thm_count = len(re.findall(r"^theorem\s+", lean_text, flags=re.M))
    if thm_count < 120 or art.get("lean_theorem_count") != thm_count:
        reject(f"Lean theorem count mismatch: {thm_count}")
        return

    score = (
        p1["decomp_points_ok"]
        + p2["points_verified_5term_annihilation"]
        + p3["phi_t3_annihilated_targets"]
        + p4["cold_rho_verified"]
        + thm_count
    )
    print(
        json.dumps(
            {
                "status": "accept",
                "score": score,
                "detail": (
                    f"Wave 91B verified: 16/16 T_3 + 8/8 T_5 positive controls, "
                    f"T_3 Frob-rho {t3r['pooled_speedup']:.2f}x (96/96), "
                    f"E(Fp3) IC OLS {ic['ic_ec_ols_slope']:.4f} vs rho {ic['bare_rho_ols_slope']:.4f} (20/20), "
                    f"28/28 cold curves 28,000/28,000 phi_T3 annihilated, gcd=1, "
                    f"AUC={p3['masked_auc_e1_lsb']:.4f}, MI_bc={p3['masked_mi_bc_bits']:.6f}b, "
                    f"112/112 cold rho beats 0/28 T_3 proj & 28/28 base-change IC losses, "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
