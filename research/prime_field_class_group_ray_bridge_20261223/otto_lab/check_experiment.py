#!/usr/bin/env python3
"""Otto certificate verifier for CLASS-GROUP-RAY-FIBER-BRIDGE-20261223."""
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

    ctrl = data["controls"]
    csum = data["census_summary"]
    dsum = data["dlp_summary"]
    fcells = data["feature_cells"]
    dcells = data["dlp_cells"]

    ok_verdict = (
        data.get("verdict") == "OBSTRUCTION_CONFIRMED"
        and data.get("falsifier_fired") is False
        and data.get("falsifier_f1_fired") is False
        and data.get("falsifier_f2_fired") is False
    )
    ok_controls = (
        data.get("controls_all_passed") is True
        and ctrl["planted_cofactor2_passed"] == ctrl["planted_cofactor2_total"] == 10240
        and ctrl["prime_order_chm_all_plus1"] == ctrl["prime_order_chm_total"] == 15360
        and ctrl["padic_e1_nonzero_collapsed"] == ctrl["padic_e1_nonzero_total"] > 0
        and ctrl["greenberg_jet1_shift_invariance_passed"]
        == ctrl["greenberg_jet1_shift_invariance_total"]
        > 0
        and ctrl["loop_endo_linearity_passed"] == ctrl["loop_endo_linearity_total"] == 480
        and ctrl["k1_tate_selfpair_passed"] == ctrl["k1_tate_selfpair_total"] == 64
    )
    ok_census = (
        len(fcells) == 66
        and csum["feature_cell_count"] == 66
        and {c["disc_abs"] for c in fcells} == {23, 31, 59}
        and all(not c["f1_triggered"] for c in fcells)
        and float(data["total_wall_s"]) < 90.0
    )
    ok_dlp = (
        len(dcells) == 12
        and dsum["all_verified"] is True
        and {c["disc_abs"] for c in dcells} == {23, 31, 59}
        and {c["bits"] for c in dcells} == {14, 16, 18, 20}
        and all(
            c["crater_verified"] == c["solves_pooled"] == 32
            and c["rho_verified"] == c["solves_pooled"] == 32
            and not c["f2_triggered"]
            for c in dcells
        )
    )

    spec = yaml.safe_load((exp / "experiment.yaml").read_text(encoding="utf-8"))
    ok_yaml = (
        spec.get("schema") == "crypto.experiment/v1"
        and spec.get("id") == "EXP-PRIMEIC-CLASSGROUPRAY-001"
        and all(
            hashlib.sha256((repo / item["path"]).read_bytes()).hexdigest() == item["sha256"]
            for item in spec["source"]["frozen"]
        )
    )

    lean_dir = exp / "lean"
    lean_src = (lean_dir / "ClassGroupRayBridge.lean").read_text(encoding="utf-8")
    code_only = "\n".join(
        ln.split("--")[0] for ln in lean_src.splitlines() if not ln.strip().startswith("--")
    )
    ok_no_sorry = (
        "sorry" not in code_only
        and "native_decide" not in code_only
        and "#print axioms" in lean_src
    )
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
        and ok_census
        and ok_dlp
        and ok_yaml
        and ok_no_sorry
        and ok_lean_build
    )
    status = "accept" if all_ok else "reject"
    detail = (
        f"verdict={data.get('verdict')}, controls={ok_controls}, census_66={ok_census}, "
        f"dlp_12={ok_dlp}, yaml_frozen={ok_yaml}, lean_no_sorry={ok_no_sorry}, "
        f"lean_build={ok_lean_build}"
    )
    print(json.dumps({"status": status, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
