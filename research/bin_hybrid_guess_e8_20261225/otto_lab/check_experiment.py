#!/usr/bin/env python3
"""Otto certificate verifier for BIN-HYBRID-GUESS-E8-20261225."""
from __future__ import annotations

import hashlib
import json
import re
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

    dec = data["decision"]
    p1 = data["panel1"]
    p2 = data["panel2"]
    p3 = data["panel3"]

    ok_verdict = (
        data.get("verdict") == "S_LIN_LEAD_CLOSED"
        and data.get("controls_all_passed") is True
        and data.get("transfers_to_prime_field_fp") is False
        and dec.get("s_lin_favoured") is True
        and dec.get("kappa_4") == 0
        and dec.get("kappa_5") == 0
        and dec.get("kappa_6") == 0
        and dec.get("kappa_7") == 2
        and dec.get("kappa_8_lower_bound", 0) >= 4
        and dec.get("e8_censored_gt_kmax") == 7
        and dec.get("e8_total_unsat") == 8
        and dec.get("e8_frozen_repro_ok") is True
        and dec.get("l7_hist_repro_ok") is True
    )
    ok_panel1 = (
        p1["msolve_total"] == 22
        and p1["msolve_agreed"] == 22
        and abs(float(p1["msolve_parity_rate"]) - 1.0) < 1e-12
        and p1["sat_witnesses_verified"] == p1["sat_witnesses_total"] == 84
        and p1["sat_branches_tested"] == 9
        and p1["sat_false_unsat"] == 0
    )
    ok_panel2 = (
        len(p2["ladder_summary"]) == 5
        and len(p2["draws"]) == 46
        and all(not d["capped"] for d in p2["draws"])
        and len(p2["controls"]) == 8
    )
    m4_rows = [row for row in p3["cost_table"] if row["m"] == 4]
    ok_panel3 = (
        p3.get("transfers_to_prime_field_fp") is False
        and len(m4_rows) >= 20
        and all(float(row["vs_rho_bits"]) >= 7.6 for row in m4_rows)
    )

    spec = yaml.safe_load((exp / "experiment.yaml").read_text(encoding="utf-8"))
    ok_yaml = (
        spec.get("schema") == "crypto.experiment/v1"
        and spec.get("id") == "EXP-BINIC-HYBRIDGUESS-E8-001"
        and all(
            hashlib.sha256((repo / item["path"]).read_bytes()).hexdigest() == item["sha256"]
            for item in spec["source"]["frozen"]
        )
    )

    lean_dir = exp / "lean"
    lean_src = (lean_dir / "BinHybridGuessE8.lean").read_text(encoding="utf-8")
    no_blocks = re.sub(r"/-.*?-/", "", lean_src, flags=re.S)
    code_only = "\n".join(
        ln.split("--")[0] for ln in no_blocks.splitlines() if not ln.strip().startswith("--")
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
        and ok_panel1
        and ok_panel2
        and ok_panel3
        and ok_yaml
        and ok_no_sorry
        and ok_lean_build
    )
    status = "accept" if all_ok else "reject"
    detail = (
        f"verdict={data.get('verdict')}, p1_msolve_22_22={ok_panel1}, "
        f"p2_draws_46={ok_panel2}, p3_rho_floor={ok_panel3}, yaml_frozen={ok_yaml}, "
        f"lean_no_sorry={ok_no_sorry}, lean_build={ok_lean_build}"
    )
    print(json.dumps({"status": status, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
