#!/usr/bin/env python3
"""Pinned Otto V0-certificate checker for Wave 46B (Arm A volcano norm + Arm B AG code)."""
import json
import pathlib
import re
import sys


def main() -> None:
    payload = json.loads(sys.stdin.read() or "{}")
    artifact = payload.get("artifact", {})
    results_path = pathlib.Path(artifact.get("results_path", "data/results.json"))
    lean_path = pathlib.Path(artifact.get("lean_path", "lean/VolcanoNormAgCode.lean"))

    d = json.loads(results_path.read_text(encoding="utf-8"))
    a = d["arm_a"]
    b = d["arm_b"]
    lean_src = lean_path.read_text(encoding="utf-8")

    theorem_count = len(re.findall(r"(?m)^theorem\s+", lean_src))
    lean_no_block = re.sub(r"/-[\s\S]*?-/", "", lean_src)
    lean_no_comments = re.sub(r"--[^\n]*", "", lean_no_block)
    sorry_hits = len(re.findall(r"\bsorry\b", lean_no_comments))

    checks = [
        ("replay_bit_identical", d.get("replay_bit_identical") is True),
        ("arm_a_cells_55", len(a["cells"]) == 55),
        ("arm_a_maximal_exact_norm_n", a["maximal_exact_norm_n_hits"] == a["maximal_total"] == 30),
        ("arm_a_r3_collapse_100pct", a["r3_collapse_100pct"] is True),
        ("arm_a_r4_collapse_100pct", a["r4_collapse_100pct"] is True),
        ("arm_a_volcano_velu_exact", a["volcano_velu_exact_count"] == a["volcano_velu_total"] == 10),
        ("arm_a_svp2_slope_sqrt", 0.45 <= a["slope_svp2_euclid"]["slope"] <= 0.55),
        ("arm_a_babai2_slope_sqrt", 0.45 <= a["slope_babai2_euclid"]["slope"] <= 0.55),
        ("arm_a_gen_rho_slope_sqrt", 0.45 <= a["slope_generic_rho"]["slope"] <= 0.55),
        ("arm_b_planted_100pct", b["planted_recovery_rate"] == 1.0),
        ("arm_b_real_target_0pct", b["real_target_recovery_rate"] == 0.0),
        ("arm_b_sub_dist_0pct", b["sub_dist_survival_rate"] == 0.0),
        ("arm_b_thresh_rel_100pct", b["thresh_relation_match_rate"] == 1.0),
        ("arm_b_thresh_nonrel_0pct", b["thresh_nonrel_false_positive_rate"] == 0.0),
        ("arm_b_over_group_chance", b["over_group_hit_rate"] < 0.01),
        ("arm_b_m4_slope_linear", b["slope_ag_m4_ops"]["slope"] >= 0.85),
        ("lean_theorems_ge_28", theorem_count >= 28),
        ("lean_zero_sorry", sorry_hits == 0),
    ]
    failed = [name for name, ok in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "detail": f"failed checks: {', '.join(failed)}"}))
    else:
        print(json.dumps({
            "status": "accept",
            "detail": (
                f"all {len(checks)} Wave 46B checks passed: "
                f"arm_a=55 cells (30/30 norm=N, 100% r3/r4 collapse, 10/10 Velu floors), "
                f"arm_b=20 syndrome+4 e2e cells (100% planted, 0% real, 0% sub-dist, 100% Abel-Jacobi), "
                f"lean={theorem_count} theorems, 0 sorry"
            ),
        }))


if __name__ == "__main__":
    main()
