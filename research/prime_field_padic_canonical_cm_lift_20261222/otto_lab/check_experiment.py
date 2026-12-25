#!/usr/bin/env python3
"""Otto certificate verifier for PADIC-CANONICAL-CM-LIFT-20261222."""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import yaml


def main() -> int:
    msg = json.load(sys.stdin)
    art = msg.get("artifact", {})
    lab = Path(__file__).resolve().parent
    exp = lab.parent
    repo = exp.parent.parent

    res_path = exp / art.get("results_file", "results/measurements.json")
    data = json.loads(res_path.read_text(encoding="utf-8"))

    psum = data["padic_summary"]
    csum = data["cm_summary"]
    pcells = data["padic_pooled_cells"]
    ccells = data["cm_cells"]

    ok_verdict = (
        data.get("verdict") == "OBSTRUCTION_CONFIRMED"
        and data.get("falsifier_fired") is False
        and data.get("falsifier_f1_fired") is False
        and data.get("falsifier_f2_fired") is False
    )
    ok_controls = (
        data.get("controls_all_passed") is True
        and psum["planted_passed"] == psum["planted_total"] == 1600
        and psum["eigenlift_kernel_zero_passed"] == 1600
        and psum["anomalous_passed"] == psum["anomalous_total"] == 1600
        and psum["anomalous_canonical_zero_passed"] == 1600
        and psum["torsor_bijection_p101_passed"] == psum["torsor_bijection_p101_curves"] == 8
    )
    ok_padic_grid = (
        len(pcells) == 16
        and {c["p"] for c in pcells} == {101, 257, 509, 1009}
        and {c["rule"] for c in pcells}
        == {"y_hensel", "x_teichmuller", "phi2_isogeny", "min_padic_val"}
        and all(not c["falsifier_f1_cell"] for c in pcells)
    )
    ok_cm_grid = (
        len(ccells) == 20
        and {c["disc"] for c in ccells} == {7, 8, 11, 19, 43}
        and {c["bits"] for c in ccells} == {16, 18, 20, 22}
        and csum["all_verified"] is True
        and all(
            c["cm_verified"] == c["solves_pooled"] == 16
            and c["rho_verified"] == c["solves_pooled"] == 16
            and not c["falsifier_f2_cell"]
            for c in ccells
        )
        and abs(float(csum["curve_height_slope"])) < 1e-9
        and float(csum["min_ops30_ratio_20_22"]) > 1.0
    )

    spec = yaml.safe_load((exp / "experiment.yaml").read_text(encoding="utf-8"))
    ok_yaml = (
        spec.get("schema") == "crypto.experiment/v1"
        and spec.get("id") == "EXP-PRIMEIC-PADICCMLIFT-001"
        and all(
            hashlib.sha256((repo / item["path"]).read_bytes()).hexdigest() == item["sha256"]
            for item in spec["source"]["frozen"]
        )
    )

    lean_dir = exp / "lean"
    lean_src = (lean_dir / "PadicCmLift.lean").read_text(encoding="utf-8")
    # Strip comments before checking for sorry
    code_only = "\n".join(
        ln.split("--")[0] for ln in lean_src.splitlines() if not ln.strip().startswith("--")
    )
    ok_no_sorry = "sorry" not in code_only.replace("zero sorry", "")
    lean_res = subprocess.run(
        ["lake", "build"],
        cwd=str(lean_dir),
        capture_output=True,
        text=True,
    )
    ok_lean_build = lean_res.returncode == 0

    all_ok = (
        ok_verdict
        and ok_controls
        and ok_padic_grid
        and ok_cm_grid
        and ok_yaml
        and ok_no_sorry
        and ok_lean_build
    )
    status = "accept" if all_ok else "reject"
    detail = (
        f"verdict={data.get('verdict')}, controls={ok_controls}, padic_grid={ok_padic_grid}, "
        f"cm_grid={ok_cm_grid}, yaml_frozen={ok_yaml}, lean_no_sorry={ok_no_sorry}, "
        f"lean_build={ok_lean_build}"
    )
    print(json.dumps({"status": status, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
