#!/usr/bin/env python3
"""Otto certificate verifier for ODD-PRIME-GHS-COVER-FLOOR-20261225."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path


def main() -> int:
    msg = json.load(sys.stdin)
    art = msg.get("artifact", {})
    lab = Path(__file__).resolve().parent
    exp = lab.parent

    res_path = exp / art.get("results_file", "results/summary.json")
    data = json.loads(res_path.read_text(encoding="utf-8"))

    ctrl = data["controls"]
    ok_ctrl = (
        ctrl.get("all_char2_ok") is True
        and ctrl.get("all_regression_ok") is True
        and ctrl.get("exact_counts_ok") is True
        and ctrl.get("density_slope_ok") is True
    )
    ok_verdict = data.get("verdict") == art.get(
        "expected_verdict", "FLOORS_CERTIFIED_AND_PRIME_TRANSFER_REFUTED"
    )
    ok_no_fp = data.get("transfers_to_prime_field_fp") is False

    p2 = data["panel2"]
    exact_by_q = {row["q"]: row for row in p2["n7_exact_small"]}
    ok_counts = (
        exact_by_q[3]["j_genus7"] == 147
        and exact_by_q[3]["j_split"] == 365
        and exact_by_q[5]["j_genus7"] == 1253
        and exact_by_q[5]["j_split"] == 13021
        and exact_by_q[7]["j_genus7"] == 4782
        and exact_by_q[7]["j_split"] == 137258
        and p2["n7_q11"]["j_split_exact"] == 3_247_862
        and p2["n7_q11"]["stratified_hits_nonsplit"] == 0
        and p2["q3_stratified"]["total_violations"] == 0
        and p2["q3_stratified"]["p7_mismatches"] == 0
        and p2["q3_stratified"]["hyp_at_g7_count"] == 0
    )

    lean_dir = exp / "lean"
    lean_src = (lean_dir / "OddPrimeGhsCoverFloor.lean").read_text(encoding="utf-8")
    # Check no sorry tactic (ignore comment mentioning "zero `sorry`")
    code_lines = [
        ln
        for ln in lean_src.splitlines()
        if not ln.strip().startswith("--") and not ln.strip().startswith("/-") and not ln.strip().startswith("*")
    ]
    ok_no_sorry = all("sorry" not in ln for ln in code_lines)
    thm_count = sum(1 for ln in lean_src.splitlines() if ln.startswith("theorem "))
    ok_thm_count = thm_count >= 40
    lean_res = subprocess.run(
        ["lake", "build"],
        cwd=str(lean_dir),
        capture_output=True,
        text=True,
    )
    ok_lean_build = lean_res.returncode == 0

    all_ok = (
        ok_ctrl
        and ok_verdict
        and ok_no_fp
        and ok_counts
        and ok_no_sorry
        and ok_thm_count
        and ok_lean_build
    )
    status = "accept" if all_ok else "reject"
    detail = (
        f"controls={ok_ctrl}, verdict={data.get('verdict')}, no_fp={ok_no_fp}, "
        f"counts={ok_counts}, lean_theorems={thm_count}, lean_no_sorry={ok_no_sorry}, "
        f"lean_build={ok_lean_build}"
    )
    print(json.dumps({"status": status, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
