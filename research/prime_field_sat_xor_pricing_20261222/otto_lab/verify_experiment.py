#!/usr/bin/env python3
"""Pinned Otto certificate checker inside otto_lab for SAT-XOR-PDP-PRICING-20261222."""
from __future__ import annotations
import json, sys
from pathlib import Path

EXP_DIR = Path(__file__).resolve().parent.parent

def main() -> int:
    if len(sys.argv) > 1:
        ap = Path(sys.argv[1])
        if not ap.exists():
            print(json.dumps({"status": "reject", "detail": f"missing {ap}"}))
            return 0
        _ = json.loads(ap.read_text())
    s = json.loads((EXP_DIR / "data" / "summary.json").read_text())
    for name in ("REPORT.md", "REPORT.svg", "REPORT.pdf"):
        p = EXP_DIR / name
        if not p.exists() or p.stat().st_size >= 65536:
            print(json.dumps({"status": "reject", "detail": f"bad report {name}"}))
            return 0
    lean_txt = (EXP_DIR / "lean" / "SatPricingBound.lean").read_text()
    if "sorry" in lean_txt:
        print(json.dumps({"status": "reject", "detail": "sorry in Lean"}))
        return 0
    par = s["parity"]
    if par["mitm_parity_ok"] != par["mitm_solved"] or par["mitm_solved"] < 2160:
        print(json.dumps({"status": "reject", "detail": "mitm parity fail"}))
        return 0
    if par["bitblast_parity_ok"] != par["bitblast_solved"]:
        print(json.dumps({"status": "reject", "detail": "bitblast parity fail"}))
        return 0
    if s["cost_falsifier_triggered"] is not False:
        print(json.dumps({"status": "reject", "detail": "cost falsifier unexpectedly true"}))
        return 0
    print(json.dumps({
        "status": "accept",
        "detail": f"MITM {par['mitm_parity_ok']}/{par['mitm_solved']}, bitblast {par['bitblast_parity_ok']}/{par['bitblast_solved']}, Lean 0 sorry, cost_falsifier={s['cost_falsifier_triggered']}",
    }))
    return 0

if __name__ == "__main__":
    sys.exit(main())
