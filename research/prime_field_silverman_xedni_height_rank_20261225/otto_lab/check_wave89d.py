"""Pinned Otto certificate checker for Wave 89D
(PRIME-SILVERMAN-XEDNI-CALCULUS-HEIGHT-RANK-WALL-20261225, EXP-PXED-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-silverman-xedni-height-rank/results.json.
2. All preregistered Panels 1-4 integrity gates:
   - Panel 1: 280/280 exact cold 4-point Xedni lifts, 28/28 planted 37a1 verified O(1)
     recoveries with OLS ops slope < 0.10 and OLS ms slope < 0.10.
   - Panel 2: 3/3 Mestre-Nagao monotonic bounds (B in {100, 250, 500}) ordering
     11a1 < 37a1 < 389a1 < 5077a1 with algebraic identity parity.
   - Panel 3: 280 cold r=4 lifts with min log2|Delta|/log2 p > 4.0 and linear-in-b blowup;
     28/28 LLL-reduced r=5 lifts verified; 0/336,000 cold relations surviving 8 good primes;
     positive mean Mestre-Nagao S(E_lift, 200) > 0; 0/28 Mestre-filtered cold recoveries
     across 91,840 checked vectors in [-4,4]^4\{0}.
   - Panel 4: 112/112 verified W=16 negation Pollard rho solves (steps OLS in [0.42, 0.58],
     peak RAM < 2048 B) vs 0/28 cold Xedni recoveries.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/SilvermanXedniHeightRankWall.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-silverman-xedni-height-rank" / "results.json"
    lean_path = study_dir / "lean" / "SilvermanXedniHeightRankWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or SilvermanXedniHeightRankWall.lean"}))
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
        (p1["cold_r4_lifts_total"] == 280 and p1["cold_r4_lifts_exact_parity"] == 280, "panel1 cold lift parity != 280/280"),
        (p1["planted_37a1_curves"] == 28 and p1["planted_37a1_verified"] == 28, "panel1 planted 37a1 != 28/28"),
        (p1["planted_ops_ols"]["slope"] < 0.10 and p1["planted_ms_ols"]["slope"] < 0.10, "panel1 planted OLS >= 0.10"),
        (p2["bounds_tested"] == 3 and p2["monotonic_bounds_ok"] == 3, "panel2 Mestre-Nagao monotonic != 3/3"),
        (p3["cold_curves"] == 28 and p3["cold_r4_lifts"] == 280, "panel3 cold r=4 counts mismatch"),
        (p3["cold_r5_lll_lifts"] == 28 and p3["cold_r5_lll_verified"] == 28, "panel3 r=5 LLL counts mismatch"),
        (p3["r4_min_delta_over_log2p"] > 4.0 and p3["r4_delta_log2_ols_vs_log2p"]["slope"] > 12.0, "panel3 height blowup failed"),
        (p3["r4_coeff_log2_ols_vs_log2p"]["slope"] > 5.0, "panel3 coeff blowup slope <= 5.0"),
        (p3["r5_lll_coeff_log2_ols_vs_log2p"]["slope"] >= 3.0, "panel3 r5 LLL slope < 3.0"),
        (p3["total_candidates_b3"] == 336000 and p3["total_cold_r4_relations"] == 0, "panel3B cold relations != 0/336000"),
        (p3["cold_r4_recoveries"] == 0, "panel3B cold r4 recoveries != 0"),
        (p3["mestre_cold_b200_mean"] > 0.0 and p3["mestre_cold_b200_frac_positive"] == 1.0, "panel3C Mestre high-rank bias failed"),
        (p3["mestre_filtered_candidates_b4"] == 91840 and p3["mestre_filtered_relations"] == 0 and p3["mestre_filtered_recoveries"] == 0, "panel3C Mestre filtered != 0/28"),
        (p4["cold_rho_runs"] == 112 and p4["cold_rho_verified"] == 112, "panel4 rho != 112/112"),
        (0.42 <= p4["cold_rho_steps_ols"]["slope"] <= 0.58, "panel4 rho steps OLS outside [0.42, 0.58]"),
        (p4["cold_rho_max_peak_bytes"] < 2048, "panel4 rho peak bytes >= 2048"),
        (p4["cold_xedni_4pt_recoveries"] == 0 and p4["cold_xedni_mestre_filtered_recoveries"] == 0, "panel4 cold xedni recoveries != 0"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "standard axioms" not in ln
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
                    f"Wave 89D verified: P1 280/280 exact lifts + 28/28 planted 37a1 O(1) "
                    f"(ops OLS {p1['planted_ops_ols']['slope']:.4f}), P2 3/3 Mestre-Nagao monotonic, "
                    f"P3 delta/log2p mean {p3['r4_mean_delta_over_log2p']:.2f}x + 0/336000 cold rels + "
                    f"0/91840 Mestre-filtered rels (S200 mean {p3['mestre_cold_b200_mean']:.2f}), "
                    f"P4 112/112 W=16 rho (steps OLS {p4['cold_rho_steps_ols']['slope']:.4f}, {p4['cold_rho_max_peak_bytes']} B), "
                    f"P5 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
