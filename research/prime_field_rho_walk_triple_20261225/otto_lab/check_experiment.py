#!/usr/bin/env python3
"""Otto certificate verifier for PRIME-RHO-WALK-TRIPLE-20261225."""
import json
import re
import subprocess
import sys
from pathlib import Path


def main() -> int:
    msg = json.load(sys.stdin)
    art = msg.get("artifact", {})
    lab = Path(__file__).resolve().parent
    exp = lab.parent

    res_path = exp / art.get("results_file", "results/measurements.json")
    data = json.loads(res_path.read_text())
    ctrl = data["controls"]

    ok_verdict = data.get("verdict") == art.get(
        "expected_verdict", "TRIPLE_LEADS_RESOLVED_CONSTANT_FACTORS_ONLY"
    )
    ok_p1 = (
        ctrl.get("panel1_ok") is True
        and ctrl.get("panel1_all_batched_lose") is True
        and data["panel1"]["total_solves"] == data["panel1"]["total_verified"]
        and data["panel1"]["total_solves"] >= 1000
    )
    ok_p2 = (
        ctrl.get("panel2_ok") is True
        and ctrl.get("panel2_aa_bit_exact") is True
        and ctrl.get("panel2_aa_ops_per_step_rel_diff", 1.0) <= 0.02
        and ctrl.get("panel2_shared_index_zero_inter_walk") is True
        and ctrl.get("panel2_shared_index_diff_invariant_100pct") is True
        and ctrl.get("panel2_no_arm_breaks_one_add_floor") is True
        and ctrl.get("panel2_epoch_rotation_penalized") is True
    )
    ok_p3 = (
        ctrl.get("panel3_ok") is True
        and ctrl.get("panel3_total_trap_starts", 0) >= 100000
        and ctrl.get("panel3_escape_full_max_short_trap_rate", 1.0) < 0.001
        and ctrl.get("panel3_escape_full_max_overhead_pct", 100.0) < 2.0
        and ctrl.get("panel3_e2e_solves", 0) >= 1000
        and ctrl.get("panel3_e2e_solves") == ctrl.get("panel3_e2e_verified")
        and ctrl.get("panel3_ols_slopes_ok") is True
    )

    lean_dir = exp / "lean"
    lean_src = (lean_dir / "PrimeRhoWalkTriple.lean").read_text()
    ok_no_sorry = "sorry" not in lean_src
    thm_count = len(re.findall(r"^theorem\s+", lean_src, flags=re.MULTILINE))
    ok_thm_count = thm_count >= 32
    lean_res = subprocess.run(
        ["lake", "build"],
        cwd=str(lean_dir),
        capture_output=True,
        text=True,
    )
    ok_lean_build = lean_res.returncode == 0

    all_ok = (
        ok_verdict
        and ok_p1
        and ok_p2
        and ok_p3
        and ok_no_sorry
        and ok_thm_count
        and ok_lean_build
    )
    status = "accept" if all_ok else "reject"
    detail = (
        f"verdict={ok_verdict}, p1={ok_p1}, p2={ok_p2}, p3={ok_p3}, "
        f"lean_no_sorry={ok_no_sorry}, lean_theorems={thm_count}, lean_build={ok_lean_build}"
    )
    print(json.dumps({"status": status, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
