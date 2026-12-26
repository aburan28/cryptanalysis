#!/usr/bin/env python3
"""Pinned Otto certificate checker for SAT-XOR-PDP-PRICING-20261222."""

from __future__ import annotations

import json
import sys
from pathlib import Path

EXP_DIR = Path(__file__).resolve().parent


def main() -> int:
    # Otto certificate checkers receive the artifact path as argv[1] when run via `otto verify`.
    artifact_path = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    if artifact_path is not None:
        if not artifact_path.exists():
            print(f"FAIL: artifact missing: {artifact_path}")
            return 1
        _ = json.loads(artifact_path.read_text())

    summary_path = EXP_DIR / "data" / "summary.json"
    report_md = EXP_DIR / "REPORT.md"
    report_svg = EXP_DIR / "REPORT.svg"
    report_pdf = EXP_DIR / "REPORT.pdf"
    lean_file = EXP_DIR / "lean" / "SatPricingBound.lean"

    for p in (summary_path, report_md, report_svg, report_pdf, lean_file):
        if not p.exists():
            print(f"FAIL: missing {p}")
            return 1

    for p in (report_md, report_svg, report_pdf):
        if p.stat().st_size >= 65536:
            print(f"FAIL: {p.name} exceeds 64 KiB ({p.stat().st_size} bytes)")
            return 1

    if "sorry" in lean_file.read_text():
        print("FAIL: sorry found in SatPricingBound.lean")
        return 1

    s = json.loads(summary_path.read_text())
    par = s["parity"]
    if par["mitm_parity_ok"] != par["mitm_solved"] or par["mitm_solved"] < 2160:
        print(f"FAIL: MITM parity {par['mitm_parity_ok']}/{par['mitm_solved']}")
        return 1
    if par["bitblast_parity_ok"] != par["bitblast_solved"]:
        print(f"FAIL: bitblast parity {par['bitblast_parity_ok']}/{par['bitblast_solved']}")
        return 1
    if s["cost_falsifier_triggered"] is not False:
        print("FAIL: unexpected cost_falsifier_triggered value")
        return 1

    print(json.dumps({
        "verdict": "accepted",
        "experiment_id": s["experiment_id"],
        "mitm_parity": f"{par['mitm_parity_ok']}/{par['mitm_solved']}",
        "cost_falsifier_triggered": s["cost_falsifier_triggered"],
        "alpha_falsifier_triggered": s["alpha_falsifier_triggered"],
    }))
    return 0


if __name__ == "__main__":
    sys.exit(main())
