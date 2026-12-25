#!/usr/bin/env python3
"""Otto certificate verifier for HUMBERT-G5-2LP-WALL-CROSSOVER-20261222."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path


def main() -> int:
    msg = json.load(sys.stdin)
    art = msg.get("artifact", {})
    lab = Path(__file__).resolve().parent
    exp = lab.parent

    res_path = exp / art.get("results_file", "results/measurements.json")
    data = json.loads(res_path.read_text(encoding="utf-8"))
    ctrl = data["controls"]

    ok_ctrl = (
        ctrl.get("panel1_all_ok") is True
        and ctrl.get("planted_control_ok") is True
        and ctrl.get("aa_determinism_ok") is True
        and ctrl.get("all_blind_recovery_ok") is True
        and ctrl.get("uniform_cofactor_h4_ok") is True
        and ctrl.get("all_pure_ic_ok") is True
        and ctrl.get("all_cells_positive_2lp_cycles") is True
        and ctrl.get("all_primes_2lp_beats_1lp") is True
        and ctrl.get("q1327_replicates_sub_rho_ops30") is True
        and ctrl.get("slope_sub_rho_ok") is True
        and ctrl.get("top2_dual_crossover_lt_065") is True
        and ctrl.get("q3203_pooled_dual_lt_050") is True
    )
    ok_verdict = (
        data.get("verdict") == art.get("expected_verdict", "SUPPORTED")
        and data.get("falsifier_triggered") is True
    )
    ok_cells = (
        len(data["cells"]) == 60
        and data["total_blind_solves"] == 180
        and data["verified_blind_solves"] == 180
        and all(
            c["verified"]
            and c["cofactor_h"] == 4
            and c["e_order"] == 4 * c["r"]
            and c["is_ordinary"]
            and c["j_not_0_1728"]
            and c["j_orbit_4"]
            and c["humbert_2lp_gttd"]["pure_ic_unfolded_ratio"] < 0.01
            and c["humbert_2lp_gttd"]["balanced_2lp_cycles"] > 0
            for c in data["cells"]
        )
    )
    ok_nontransfer = data.get("transfers_to_prime_field_fp") is False

    lean_dir = exp / "lean"
    lean_src = (lean_dir / "HumbertG5WallCrossover.lean").read_text(encoding="utf-8")
    ok_no_sorry = "sorry" not in lean_src.lower()
    env = os.environ.copy()
    home = str(Path.home())
    env["PATH"] = f"{home}/.elan/bin:{home}/.local/bin:" + env.get("PATH", "")
    lean_res = subprocess.run(
        ["lake", "build"],
        cwd=str(lean_dir),
        env=env,
        capture_output=True,
        text=True,
    )
    ok_lean_build = lean_res.returncode == 0

    all_ok = (
        ok_ctrl
        and ok_verdict
        and ok_cells
        and ok_nontransfer
        and ok_no_sorry
        and ok_lean_build
    )
    status = "accept" if all_ok else "reject"
    detail = (
        f"controls={ok_ctrl}, verdict={data.get('verdict')}, cells_60_solves_180_h4={ok_cells}, "
        f"nontransfer_fp={ok_nontransfer}, lean_no_sorry={ok_no_sorry}, lean_build={ok_lean_build}"
    )
    print(json.dumps({"status": status, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
