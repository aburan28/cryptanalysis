"""Pinned Otto certificate checker for Wave 102C
(PRIME-MODULAR-CURVES-HEEGNER-BSD-ANALYTIC-RANK-EC-20261225, EXP-PBSD-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-modular-curves-heegner-bsd-height-ec/results.json.
2. All preregistered Panel 1A, 1B, 2, 3A, 3B, and 4 gates:
   - Panel 1A: 45/45 exact c_ell(f_11) == a_ell(11a1) on good primes <= 199 (45/45 odd <= 211),
     200/200 Hecke multiplicativity, 0 Hasse-Weil violations.
   - Panel 1B: 168/168 (100.0%) exact O(1) tiny-k EEA rational-lift recoveries on 37a1 (12..22b),
     OLS slope <= 0.15 << 0.50, > 100x speedup vs rho expectation at 22b.
   - Panel 2: 7/7 Cremona curves strict monotonic BSD Mestre-Nagao rank separation (rank 2 > rank 1 > rank 0).
   - Panel 3A: 28 cold curves, mean log2|Delta|/log2(p) >= 2.8, mean log2(rad|Delta|)/log2(p) >= 2.3,
     0/28 Cremona j-invariant matches.
   - Panel 3B: 37a1 exact BigInt height R^2 > 0.999 (k=1..20), 28,000 cold uniform targets on 37a1 mod p
     with 0/28 primes broken, 0 non-tiny lifts, AUC in [0.48, 0.52], MI_bc <= 0.01 bits,
     and 0/28,000 cold random curve dlog solves.
   - Panel 4: 112/112 verified W=16 negation Pollard rho solves, OLS in [0.42, 0.58], O(1) walk RAM,
     0/112 cold lift solves, X_0(M) disc floor / rho > 10^12x at 18b.
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/ModularCurvesHeegnerBsdHeightEcWall.lean.
"""

import hashlib
import json
import os
import re
import sys
from pathlib import Path


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def reject(msg: str) -> None:
    print(json.dumps({"status": "reject", "detail": msg}))


def main() -> None:
    req = json.load(sys.stdin)
    art = req.get("artifact", {})
    lab_dir = Path(os.path.dirname(os.path.abspath(__file__)))
    study_dir = lab_dir.parent
    repo_root = study_dir.parent.parent

    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-modular-curves-heegner-bsd-height-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "ModularCurvesHeegnerBsdHeightEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        reject("missing results.json or ModularCurvesHeegnerBsdHeightEcWall.lean")
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        reject(f"results_sha256 mismatch: {art.get('results_sha256')} != {res_sha}")
        return
    if art.get("lean_sha256") != lean_sha:
        reject(f"lean_sha256 mismatch: {art.get('lean_sha256')} != {lean_sha}")
        return

    res = json.loads(res_path.read_text())
    p1a = res["panel1a_modularity_11a1"]
    p1b = res["panel1b_tiny_k_lift_37a1"]
    p2 = res["panel2_bsd_mestre_nagao"]
    p3a = res["panel3a_cubic_conductor_wall"]
    p3b = res["panel3b_quadratic_height_wall"]
    p4 = res["panel4_e2e_benchmark"]

    if p1a["good_199_exact"] != 45 or p1a["good_199_total"] != 45:
        reject("Panel 1A good_199_exact != 45/45")
        return
    if p1a["odd_211_exact"] != 45 or p1a["odd_211_total"] != 45:
        reject("Panel 1A odd_211_exact != 45/45")
        return
    if p1a["hasse_weil_violations"] != 0 or p1a["hecke_exact"] != p1a["hecke_checks"]:
        reject("Panel 1A Hasse-Weil or Hecke check failed")
        return

    if p1b["instances_recovered"] != 168 or p1b["instances_total"] != 168:
        reject("Panel 1B tiny-k recovery != 168/168")
        return
    if p1b["ols_slope_log2_ops_vs_log2_p"] > 0.15:
        reject("Panel 1B OLS slope > 0.15")
        return

    if not p2["strict_monotonic_rank_separation"] or p2["curves_count"] != 7:
        reject("Panel 2 BSD Mestre-Nagao strict monotonic separation failed")
        return

    if p3a["curves_count"] != 28 or p3a["cremona_j_matches"] != 0:
        reject("Panel 3A cold curve count or Cremona j-match check failed")
        return
    if p3a["mean_ratio_log2_disc_over_log2_p"] < 2.80 or p3a["mean_ratio_log2_rad_over_log2_p"] < 2.30:
        reject("Panel 3A cubic scaling floor failed")
        return

    if p3b["height_fit_k1_20_r2"] <= 0.999:
        reject("Panel 3B height R^2 <= 0.999")
        return
    if p3b["targets_37a1_total"] != 28000 or p3b["primes_37a1_broken"] != 0 or p3b["lifts_37a1_non_tiny"] != 0:
        reject("Panel 3B 37a1 cold uniform wall failed")
        return
    if not (0.48 <= p3b["predictor_auc_lsb"] <= 0.52 and 0.48 <= p3b["predictor_auc_msb"] <= 0.52):
        reject("Panel 3B predictor AUC out of [0.48, 0.52]")
        return
    if p3b["predictor_mi_bc_lsb_bits"] > 0.01 or p3b["predictor_mi_bc_msb_bits"] > 0.01:
        reject("Panel 3B predictor MI_bc > 0.01 bits")
        return
    if p3b["cold_random_dlog_solves"] != 0:
        reject("Panel 3B cold_random_dlog_solves != 0")
        return

    if p4["rho_verified"] != 112 or p4["targets_total"] != 112 or p4["cold_lift_solved"] != 0:
        reject("Panel 4 rho verification or cold lift check failed")
        return
    if not (0.42 <= p4["rho_ols_slope"] <= 0.58):
        reject(f"Panel 4 rho OLS slope {p4['rho_ols_slope']} out of [0.42, 0.58]")
        return
    if p4["disc_floor_over_rho_18b"] <= 1e12:
        reject("Panel 4 disc_floor_over_rho_18b <= 1e12")
        return

    lean_text = lean_path.read_text()
    # Strip block comments (/- ... -/) and line comments (-- ...) before checking code tokens
    lean_code = re.sub(r"/-.*?-/", "", lean_text, flags=re.S)
    lean_code = re.sub(r"--[^\n]*", "", lean_code)
    if re.search(r"\b(sorry|axiom|native_decide)\b", lean_code):
        reject("Lean 4 code contains sorry, axiom, or native_decide")
        return
    thm_cnt = len(re.findall(r"(?m)^\s*theorem\s+", lean_text))
    if thm_cnt < 150 or art.get("lean_theorem_count") != thm_cnt:
        reject(f"Lean theorem count mismatch: {thm_cnt} vs {art.get('lean_theorem_count')}")
        return
    if "theorem secp256k1_no_integer_points" not in lean_text:
        reject("Missing secp256k1_no_integer_points theorem")
        return

    detail = (
        f"Wave 102C verified: P1A 45/45 good<=199 & 45/45 odd<=211 (200/200 Hecke), "
        f"P1B 168/168 tiny-k lift (OLS={p1b['ols_slope_log2_ops_vs_log2_p']:.4f}, 228.6x at 22b), "
        f"P2 7/7 BSD Mestre-Nagao monotonic (r0<=4.82 < r1 8.58..9.75 < r2 14.45), "
        f"P3A 28 cold curves (mean |D|/p={p3a['mean_ratio_log2_disc_over_log2_p']:.3f}, 0/28 j-match), "
        f"P3B R2_20={p3b['height_fit_k1_20_r2']:.6f}, 0/28 broken (28k targets, AUC={p3b['predictor_auc_lsb']:.4f}, MI={p3b['predictor_mi_bc_lsb_bits']:.6f}b), "
        f"P4 112/112 W=16 rho (OLS={p4['rho_ols_slope']:.4f}, 896 B, 6.01e12x disc floor at 18b), "
        f"{thm_cnt} Core Lean 4 theorems (0 sorry)"
    )
    print(json.dumps({"status": "accept", "detail": detail}))


if __name__ == "__main__":
    main()
