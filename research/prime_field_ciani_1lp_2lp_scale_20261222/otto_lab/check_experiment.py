#!/usr/bin/env python3
"""Otto certificate verifier for CIANI-1LP-2LP-SCALE-20261222."""
import json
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
    ok_ctrl = (
        ctrl.get("planted_control_ok") is True
        and ctrl.get("aa_determinism_ok") is True
        and ctrl.get("all_blind_recovery_ok") is True
        and ctrl.get("all_pure_ic_ok") is True
    )
    ok_verdict = data.get("verdict") == art.get("expected_verdict", "FALSIFIED")
    ok_cells = len(data["cells"]) == 8 and all(c["verified"] for c in data["cells"])
    ok_pure_ic = all(
        c["ciani_1lp_2core"]["pure_ic_ratio"] < 0.45
        and c["ciani_2lp_gain_2core"]["pure_ic_ratio"] < 0.45
        for c in data["cells"]
    )
    ok_ordinary = all(
        c["is_ordinary"] and c["j_not_0_1728"] for c in data["cells"]
    )

    lean_dir = exp / "lean"
    lean_src = (lean_dir / "CianiGainGraph.lean").read_text()
    ok_no_sorry = "sorry" not in lean_src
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
        and ok_cells
        and ok_pure_ic
        and ok_ordinary
        and ok_no_sorry
        and ok_lean_build
    )
    status = "accept" if all_ok else "reject"
    detail = (
        f"controls={ok_ctrl}, verdict={data.get('verdict')}, cells_8={ok_cells}, "
        f"pure_ic={ok_pure_ic}, ordinary={ok_ordinary}, "
        f"lean_no_sorry={ok_no_sorry}, lean_build={ok_lean_build}"
    )
    print(json.dumps({"status": status, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
