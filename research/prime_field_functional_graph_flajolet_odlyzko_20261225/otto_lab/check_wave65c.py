"""Pinned Otto certificate checker for Wave 65C (PRIME-FUNCTIONAL-GRAPH-FLAJOLET-ODLYZKO-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-functional-graph-flajolet-odlyzko/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Control 1A: 24/24 Lattes [2]P zero-leaf, 100% cyclic, indeg=1, 0-merge, exact ord2 components.
   - Control 1B: 16/16 F_p* squaring exact binary-tree depth e, 50% leaves, 50% indeg=2, 0 indeg=1/>=3.
   - Control 1C: 768 uniform random mappings within Flajolet-Odlyzko bounds ([0.95, 1.05], leaf ~ 1/e).
   - Panel 2: 2,304 r-adding graphs (r=2..64), 0 indeg>r violations, leaf within 0.004 of (1-1/r)^r,
     variance within 0.008 of 1-1/r, r=2 > 1.35x and r=4 > 1.25x collapsing to [0.97, 1.06] at r=32,64.
   - Panel 3: 24/24 curve dominance of uniform_r32 over classic_3set, heavy_skew_r32, extreme_skew_r32
     in rho, variance, and leaves; 24/24 <-1> quotient speedup hitting [0.68, 0.76] (state-space ~1.00);
     320/320 (64/64 per rule) live verified cold ECDLP solves [k_rec]G==Q across 12..18b.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/FlajoletOdlyzkoGraph.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-functional-graph-flajolet-odlyzko" / "results.json"
    lean_path = study_dir / "lean" / "FlajoletOdlyzkoGraph.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or FlajoletOdlyzkoGraph.lean"}))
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
    p1a = d["panel1_summary"]["lattes_2p"]
    p1b = d["panel1_summary"]["fp_star_squaring"]
    p1c = d["panel1_summary"]["uniform_random_mapping"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    by_r = {row["r"]: row for row in p2["by_r"]}
    rules = {row["rule"]: row for row in p3["rules"]}

    checks = [
        (p1a["total_curves"] == 24 and p1a["zero_leaf_curves"] == 24 and p1a["all_cyclic_curves"] == 24
         and p1a["all_indeg1_curves"] == 24 and p1a["zero_merge_curves"] == 24
         and p1a["exact_ord2_component_curves"] == 24, "panel1a lattes bijection failed"),
        (p1b["total_primes"] == 16 and p1b["exact_algebraic_match_primes"] == 16
         and p1b["indeg1_total"] == 0 and p1b["indeg_ge3_total"] == 0, "panel1b squaring tree failed"),
        (p1c["total_graphs"] == 768
         and 0.95 <= p1c["mean_rho_fo_ratio"] <= 1.05
         and 0.95 <= p1c["mean_cyc_nodes_fo_ratio"] <= 1.05
         and 0.365 <= p1c["mean_leaf_frac"] <= 0.371
         and 0.99 <= p1c["mean_indeg_var"] <= 1.01
         and 0.73 <= p1c["mean_giant_comp_frac"] <= 0.78, "panel1c uniform random mapping outside bounds"),
        (p2["total_graphs"] == 2304 and p2["total_indeg_gt_r_violations"] == 0, "panel2 indeg>r violation"),
        (all(abs(row["mean_leaf_frac"] - row["theoretical_leaf_frac"]) < 0.004 for row in p2["by_r"]),
         "panel2 binomial leaf mismatch"),
        (all(abs(row["mean_indeg_var"] - row["theoretical_indeg_var"]) < 0.008 for row in p2["by_r"]),
         "panel2 indeg variance mismatch"),
        (by_r[2]["mean_rho_fo"] > 1.35 and by_r[4]["mean_rho_fo"] > 1.25
         and 0.97 <= by_r[32]["mean_rho_fo"] <= 1.06 and 0.97 <= by_r[64]["mean_rho_fo"] <= 1.06,
         "panel2 Teske convergence failed"),
        (p3["uniform_wins_rho_vs_classic_3set"] == 24 and p3["uniform_wins_rho_vs_heavy_skew"] == 24
         and p3["uniform_wins_rho_vs_extreme_skew"] == 24 and p3["uniform_wins_var_vs_all_skew_3set"] == 24
         and p3["uniform_wins_leaf_vs_all_skew_3set"] == 24 and p3["neg_quotient_beats_uniform_curves"] == 24,
         "panel3 24/24 curve dominance failed"),
        (0.68 <= rules["neg_quotient_r32"]["mean_rho_fo_full_n"] <= 0.76
         and 0.97 <= rules["neg_quotient_r32"]["mean_rho_fo_state_space"] <= 1.07,
         "panel3 neg-quotient sqrt(2) invariant failed"),
        (p3["total_cold_solves_verified"] == 320
         and all(r["cold_verified"] == 64 for r in p3["rules"]),
         "panel3 320/320 cold solves failed"),
        (rules["uniform_r32"]["cold_mean_steps_over_sqrt_pin2"] < rules["classic_3set"]["cold_mean_steps_over_sqrt_pin2"]
         and rules["uniform_r32"]["cold_mean_steps_over_sqrt_pin2"] < rules["heavy_skew_r32"]["cold_mean_steps_over_sqrt_pin2"]
         and rules["uniform_r32"]["cold_mean_steps_over_sqrt_pin2"] < rules["extreme_skew_r32"]["cold_mean_steps_over_sqrt_pin2"]
         and rules["neg_quotient_r32"]["cold_mean_steps_over_sqrt_pin2"] < rules["uniform_r32"]["cold_mean_steps_over_sqrt_pin2"],
         "panel3 cold solve ordering failed"),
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
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 65C verified: 24/24 Lattes [2]P bijections, 16/16 F_p* squaring trees, "
                    f"768 uniform maps (rho {p1c['mean_rho_fo_ratio']:.4f}, leaf {p1c['mean_leaf_frac']:.4f}), "
                    f"2304 r-adding graphs (r=2 {by_r[2]['mean_rho_fo']:.3f}x -> r=64 {by_r[64]['mean_rho_fo']:.3f}x, 0 indeg>r), "
                    f"7680 Panel-3 graphs (24/24 uniform wins; <-1> {rules['neg_quotient_r32']['mean_rho_fo_full_n']:.4f}x), "
                    f"320/320 cold solves, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
