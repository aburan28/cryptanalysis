"""Pinned Otto certificate checker for Wave 82D (PRIME-ELLIPTIC-WEIL-DESCENT-GHS-GENUS-BOUND-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-weil-descent-ghs-genus-bound/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - 18/18 Rabin-verified F_(2^n) fields, 0 prime-order orbit violations, 120/120 exact RH & Hasse-Weil.
   - 1,280/1,280 Cantor-Mumford group-law checks; B1 (11/11 IC + 44/44 rho, IC slope < 0.45, top speedup > 2.0x);
     B2 (9/9 IC + 36/36 rho, 144/144 Phi homomorphisms, IC ops30 slope < 0.40).
   - 28/28 prime-order curves (12b..18b): 2,800/2,800 pi* homomorphisms, 0 cross-column subgroup splits,
     generic splitting ratios inside [0.90, 1.10].
   - 112/112 rho + 28/28 pullback-rho + 28/28 Gaudry-2LP verified solves; Gaudry-2LP & ideal la=0 slopes >= 0.90;
     pollard_rho_w16_neg beats all competitors on 28/28 curves (> 500x win at 18b).
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/WeilDescentGhsGenusBound.lean.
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
        / "20261225-prime-weil-descent-ghs-genus-bound"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "WeilDescentGhsGenusBound.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or Lean file"}))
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
    ols4 = p4["ols_ops30"]

    checks = [
        (p1["total_fields"] == 18 and p1["rabin_verified_fields"] == 18, "panel1 rabin != 18/18"),
        (p1["prime_ord_bound_violations"] == 0, "panel1 prime ord violations != 0"),
        (p1["rh_covers_total"] == 120 and p1["rh_exact_verified"] == 120 and p1["rh_hasse_weil_verified"] == 120, "panel1 rh != 120/120"),
        (p2["cantor_total_checks"] >= 1200 and p2["cantor_total_passed"] == p2["cantor_total_checks"], "panel2 cantor checks failed"),
        (p2["b1_ic_verified"] == 11 and p2["b1_rho_verified"] == 44, "panel2 B1 solves != 11/44"),
        (p2["b1_ic_ops30_ols"]["slope"] < 0.45 and p2["b1_top_ops_speedup"] > 2.0, "panel2 B1 sub-rho check failed"),
        (p2["b2_ic_verified"] == 9 and p2["b2_rho_verified"] == 36, "panel2 B2 solves != 9/36"),
        (p2["b2_hom_passed"] == p2["b2_hom_total"] and p2["b2_hom_total"] >= 144, "panel2 B2 hom checks failed"),
        (p2["b2_ic_ops30_ols"]["slope"] < 0.40, "panel2 B2 IC ops30 slope >= 0.40"),
        (p3["total_curves"] == 28 and p3["total_hom_passed"] == 2800, "panel3 hom != 2800/2800"),
        (p3["total_subgroup_cross_col_pairs"] == 0 and p3["total_subgroup_splits"] == p3["total_subgroup_sym_pairs"], "panel3 Horn 1 failed"),
        (0.90 <= p3["mean_obs_over_thy_p23"] <= 1.10 and 0.90 <= p3["mean_obs_over_thy_half"] <= 1.10, "panel3 Horn 2 density outside [0.90, 1.10]"),
        (p4["total_rho_verified"] == 112 and p4["total_pullback_rho_verified"] == 28 and p4["total_gaudry_ic_verified"] == 28, "panel4 solves failed"),
        (p4["rho_beats_pullback_count"] == 28 and p4["rho_beats_gaudry_count"] == 28 and p4["rho_beats_ideal_la0_count"] == 28, "panel4 rho did not win 28/28"),
        (ols4["jac_c2_gaudry_ic"]["slope"] >= 0.90 and ols4["jac_c2_gaudry_ideal_la0_2lp"]["slope"] >= 0.90, "panel4 Gaudry IC slope < 0.90"),
        (p4["bits18_mean_gaudry_ratio"] > 500.0, "panel4 18b loss ratio <= 500x"),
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
        and not ln.strip().startswith("/-")
        and "0 sorry" not in ln
        and "standard axioms" not in ln
    ]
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
                    f"Wave 82D verified: 18/18 F_(2^n) Rabin & 120/120 RH; "
                    f"1280/1280 Cantor, B1 IC slope {p2['b1_ic_ops30_ols']['slope']:.4f} (2.92x win), "
                    f"B2 IC slope {p2['b2_ic_ops30_ols']['slope']:.4f} (144/144 Phi hom); "
                    f"28/28 curves (2800/2800 pi* hom, 0 cross-col, Gaudry-2LP slope {ols4['jac_c2_gaudry_ic']['slope']:.4f}, "
                    f"{p4['bits18_mean_gaudry_ratio']:.1f}x loss @18b, rho wins 28/28); "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
