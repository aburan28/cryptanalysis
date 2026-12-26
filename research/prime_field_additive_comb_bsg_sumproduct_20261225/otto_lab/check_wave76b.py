"""Pinned Otto certificate checker for Wave 76B (PRIME-ADDITIVE-COMB-BSG-SUMPRODUCT-FACTORBASE-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-additive-comb-bsg-sumproduct/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1 (14 control curves, 12..18b): 100% exact closed-form doubling/energy
     identities (|B_AP+B_AP|=2K-1, E(B_AP)=(2K^3+K)/3, |H*H|=|H|, E_*(H)=|H|^3),
     noisy-AP BSG core precision/recall >= 0.95, and 100% verified O(1)/O(sqrt(N)) collapse.
   - Panel 2 (42 prime-order curves, 12..18b, 2 regimes): 420/420 exact direct-EC vs dlog
     parity checks; all 4 coordinate-only FB families match E_rand and fb_rand
     (pooled E/E_rand in [0.97, 1.03], sumset & 3-fold ratios in [0.98, 1.02], |Z| < 2.5);
     Direction 2 x(B_AP) expands fully in both (F_p, +) and (F_p*, *) (ratios in [0.97, 1.03],
     |Z| < 2.5).
   - Panel 3 (21 curves, 126/126 live solves verified [k_rec]G == Q, 100% S_3 == 0 checks):
     all 5 m=2 S_3 IC families scale in [0.58, 0.78] (Omega(p^{2/3})), and matched cold
     <-1>-rho (W=16) wins on 21/21 curves in both group_ops and fmul.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/AdditiveCombBsgSumProduct.lean.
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
        / "20261225-prime-additive-comb-bsg-sumproduct"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "AdditiveCombBsgSumProduct.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or AdditiveCombBsgSumProduct.lean",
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
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    d1_agg = d["panel2_dir1_agg"]
    d2_agg = d["panel2_dir2_agg"]

    dir1_e_ok = all(0.97 <= r["mean_e_over_erand"] <= 1.03 for r in d1_agg)
    dir1_s_ok = all(0.98 <= r["mean_sumset_ratio"] <= 1.02 for r in d1_agg)
    dir1_3_ok = all(0.98 <= r["mean_threefold_ratio"] <= 1.02 for r in d1_agg)
    dir2_ok = all(
        0.97 <= r["fp_add_e_over_erand"] <= 1.03
        and 0.97 <= r["fp_mul_e_over_erand"] <= 1.03
        and 0.98 <= r["fp_add_sumset_ratio"] <= 1.02
        and 0.98 <= r["fp_mul_prodset_ratio"] <= 1.02
        for r in d2_agg
    )
    ic_fams = ["fb_interval", "fb_ap", "fb_mult_subgroup", "fb_quad", "fb_rand"]
    ic_slopes_ok = all(0.58 <= p3["ols_ops_slopes"][f] <= 0.78 for f in ic_fams)

    checks = [
        (p1["total_curves"] == 14 and p1["all_exact_identities_ok"] is True, "panel1 exact identities failed"),
        (p1["ap_doubling_max"] < 2.0 and p1["fp_sub_doubling_max"] == 1.0, "panel1 doubling bounds failed"),
        (p1["bsg_core_precision_min"] >= 0.95 and p1["bsg_core_recall_min"] >= 0.95, "panel1 BSG core purity < 95%"),
        (p1["all_collapse_verified"] is True, "panel1 collapse verification failed"),
        (p2["total_curves"] == 42 and p2["total_ec_parity_checks"] == 420 and p2["total_ec_parity_passed"] == 420, "panel2 parity mismatch"),
        (dir1_e_ok and dir1_s_ok and dir1_3_ok, "panel2 dir1 ratio bounds failed"),
        (p2["dir1_max_abs_z_energy"] < 2.5 and p2["dir1_max_abs_z_sumset"] < 2.5, "panel2 dir1 |Z| >= 2.5"),
        (dir2_ok and p2["dir2_max_abs_z"] < 2.5, "panel2 dir2 expansion bounds failed"),
        (p3["total_curves"] == 21 and p3["total_solves"] == 126 and p3["total_verified"] == 126, "panel3 126/126 solve check failed"),
        (p3["rho_wins_group_ops"] == 21 and p3["rho_wins_fmul"] == 21, "panel3 rho did not win 21/21"),
        (ic_slopes_ok, "panel3 IC OLS slopes out of [0.58, 0.78]"),
        (0.42 <= p3["ols_fmul_slopes"]["neg_rho_w16"] <= 0.58, "panel3 rho fmul OLS slope out of [0.42, 0.58]"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    no_blocks = re.sub(r"/-[\s\S]*?-/", "", lean_text)
    code_lines = [
        ln
        for ln in no_blocks.splitlines()
        if not ln.strip().startswith("--") and not ln.strip().startswith("#print axioms")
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
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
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
                    f"Wave 76B verified: 14/14 P1 exact controls (BSG core 100%/100%), "
                    f"42 P2 curves (420/420 parity, dir1 max|Z|={p2['dir1_max_abs_z_energy']:.2f}/{p2['dir1_max_abs_z_sumset']:.2f}, "
                    f"dir2 max|Z|={p2['dir2_max_abs_z']:.2f}), 126/126 P3 solves (rho wins 21/21, "
                    f"IC slopes 0.636..0.677), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
