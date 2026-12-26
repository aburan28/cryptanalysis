#!/usr/bin/env python3
"""Otto certificate verifier for FQ2-FQ3-DESCENT-VS-RHO-20261222."""
import json
import subprocess
import sys
from pathlib import Path


def main() -> int:
    msg = json.load(sys.stdin)
    art = msg.get("artifact", {})
    lab = Path(__file__).resolve().parent
    exp = lab.parent

    res_path = exp / art.get("results_file", "results.json")
    data = json.loads(res_path.read_text())
    ctrl = data["controls"]
    ok_ctrl = (
        ctrl.get("planted_arm1_ok") is True
        and ctrl.get("planted_arm2_ok") is True
        and ctrl.get("aa_arm1_ok") is True
        and ctrl.get("aa_arm2_ok") is True
        and ctrl.get("all_blind_recovery_ok") is True
    )
    ok_verdict = data.get("verdict") == art.get("expected_verdict", "FALSIFIED")
    ok_a1 = len(data["arm1_cells"]) == 18 and all(c["verified"] for c in data["arm1_cells"])
    ok_a2 = len(data["arm2_cells"]) == 18 and all(c["verified"] for c in data["arm2_cells"])

    lean_dir = exp / "lean"
    lean_src = (lean_dir / "ExtensionDescentSlope.lean").read_text()
    ok_no_sorry = "sorry" not in lean_src
    lean_res = subprocess.run(
        ["lake", "build"],
        cwd=str(lean_dir),
        capture_output=True,
        text=True,
    )
    ok_lean_build = lean_res.returncode == 0

    all_ok = ok_ctrl and ok_verdict and ok_a1 and ok_a2 and ok_no_sorry and ok_lean_build
    status = "accept" if all_ok else "reject"
    detail = (
        f"controls={ok_ctrl}, verdict={data.get('verdict')}, "
        f"arm1_18={ok_a1}, arm2_18={ok_a2}, lean_no_sorry={ok_no_sorry}, lean_build={ok_lean_build}"
    )
    print(json.dumps({"status": status, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
