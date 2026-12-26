#!/usr/bin/env python3
"""Independent recomputation of the lift-window headline numbers.

Reads the raw `ic bench` reports of both runs and the control-curve record and
recomputes, from those files alone, every number the claim states.  It shares
no code with the layout scripts in the trunk note: the counters are summed and
divided here, so a mistake there shows up as a mismatch.

Writes a validator report in the shape `pcc.py verify_recompute` reads:
`status`, `raw_data` (every file it read, pinned by sha256, relative to this
directory) and `headline` (claimed against recomputed).

    python3 validate.py --out validator_report.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent                      # research/lift_window_20261213
ROOT = STUDY.parent.parent               # repository root
J1 = STUDY / "evidence" / "cells"        # LIFT-02, shift = 1
J0 = ROOT / "research" / "lift_bounded_oracle_20261212" / "evidence" \
     / "LIFT-01-bounded-point-lifting" / "cells"   # LIFT-01, shift = 0
CONTROL = STUDY / "evidence" / "control-curve-window.json"
CELLS = ("bench-prime-16", "bench-prime-18")

# What the claim says, verbatim.  A mismatch here is the point of this file.
CLAIMED = {
    "realization_rate_m2_p16_shift0": 6.410e-04,
    "realization_rate_m2_p16_shift1": 1.055e-02,
    "realization_rate_m2_p18_shift1": 1.262e-03,
    "certified_m2_p18_shift0": 0,
    "bounded_m2_p18_shift0": 46827,
    "rate_ratio_m2_p16": 16.46,
    "cells_per_candidate_m2_p16": 723.4,
    "cells_per_candidate_m2_p18": 728.4,
    "cost_per_certified_ratio_m2_p16": 43.9,
    "cost_per_certified_ratio_m2_p18": 37.0,
    "control_rate_shift0": 2.006e-02,
    "control_rate_shift1": 2.175e-01,
    "certified_m3to9_shift0_and_shift1": 0,
}
TOL = {"realization_rate_m2_p16_shift0": 1e-3, "realization_rate_m2_p16_shift1": 1e-3,
       "realization_rate_m2_p18_shift1": 1e-3, "rate_ratio_m2_p16": 1e-3,
       "cells_per_candidate_m2_p16": 1e-3, "cells_per_candidate_m2_p18": 1e-3,
       "cost_per_certified_ratio_m2_p16": 1e-2, "cost_per_certified_ratio_m2_p18": 1e-2,
       "control_rate_shift0": 1e-3, "control_rate_shift1": 1e-3}

read: list[Path] = []


def load(path: Path):
    read.append(path)
    return json.loads(path.read_text())


def nat(row, key):
    return ((row.get("decomposition") or {}).get("cost") or {}).get("native", {}).get(key) or 0


def totals(cells_dir: Path, cell: str, m: int):
    """(bounded relations, certified, lift cells, candidates) summed over repeats."""
    rows = load(cells_dir / cell / f"lead-m{m}.json")["rows"]
    return (sum(nat(r, "lift_modp_relations") for r in rows),
            sum(nat(r, "lift_exact_certified") for r in rows),
            sum(nat(r, "lift_cells") for r in rows),
            sum(nat(r, "lift_candidates") for r in rows))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=str(HERE / "validator_report.json"))
    a = ap.parse_args()

    got = {}
    p16_0 = totals(J0, "bench-prime-16", 2)
    p16_1 = totals(J1, "bench-prime-16", 2)
    p18_0 = totals(J0, "bench-prime-18", 2)
    p18_1 = totals(J1, "bench-prime-18", 2)
    got["realization_rate_m2_p16_shift0"] = p16_0[1] / p16_0[0]
    got["realization_rate_m2_p16_shift1"] = p16_1[1] / p16_1[0]
    got["realization_rate_m2_p18_shift1"] = p18_1[1] / p18_1[0]
    got["certified_m2_p18_shift0"] = p18_0[1]
    got["bounded_m2_p18_shift0"] = p18_0[0]
    got["rate_ratio_m2_p16"] = (got["realization_rate_m2_p16_shift1"]
                                / got["realization_rate_m2_p16_shift0"])
    got["cells_per_candidate_m2_p16"] = p16_1[2] / p16_1[3]
    got["cells_per_candidate_m2_p18"] = p18_1[2] / p18_1[3]
    # cost per certified lift = work per candidate / realization rate, ratio of windows.
    # At 18 bits shift = 0 certified none, so the rate ratio is bounded below by the
    # rule of three (3/n) and the cost ratio above by its reciprocal.
    got["cost_per_certified_ratio_m2_p16"] = (got["cells_per_candidate_m2_p16"]
                                              / got["rate_ratio_m2_p16"])
    rate18_lb = got["realization_rate_m2_p18_shift1"] / (3.0 / p18_0[0])
    got["cost_per_certified_ratio_m2_p18"] = got["cells_per_candidate_m2_p18"] / rate18_lb
    cw = load(CONTROL)
    got["control_rate_shift0"] = cw["windows"]["0"]["realization_rate"]
    got["control_rate_shift1"] = cw["windows"]["1"]["realization_rate"]
    got["certified_m3to9_shift0_and_shift1"] = sum(
        totals(d, c, m)[1] for d in (J0, J1) for c in CELLS for m in range(3, 10))

    headline = []
    for name, claimed in CLAIMED.items():
        headline.append({"name": name, "claimed": round(claimed, 10),
                         "recomputed": round(got[name], 10) if isinstance(got[name], float) else got[name],
                         "rel_tol": TOL.get(name, 1e-9)})
    bad = [h for h in headline
           if abs(h["claimed"] - h["recomputed"]) > h["rel_tol"] * max(abs(h["claimed"]), abs(h["recomputed"]), 1e-300)]
    report = {
        "schema": "validator.report/v1",
        "status": "pass" if not bad else "fail",
        "subject": "LIFT-02 lift-window phase 1 (and the recorded LIFT-01 shift = 0 census it is paired against)",
        "validator": {"path": str(Path(__file__).resolve().relative_to(ROOT)),
                      "independence": "recomputes every headline number from the raw ic bench reports; "
                                      "shares no code with the trunk note's layout scripts; producer-side, unsigned"},
        # repository-root relative, which is one of the two bases pcc.py resolves
        "raw_data": [{"path": str(p.resolve().relative_to(ROOT)),
                      "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
                     for p in sorted(set(read))],
        "headline": headline,
        "mismatches": [h["name"] for h in bad],
    }
    Path(a.out).write_text(json.dumps(report, indent=1, sort_keys=True) + "\n")
    print(f"{report['status']}: {len(headline)} headline numbers, {len(report['raw_data'])} raw files"
          + (f"; MISMATCH {report['mismatches']}" if bad else ""))
    for h in headline:
        flag = "" if h["name"] not in report["mismatches"] else "   <-- MISMATCH"
        print(f"  {h['name']:<42} claimed {h['claimed']:<12} recomputed {h['recomputed']}{flag}")
    return 0 if not bad else 1


if __name__ == "__main__":
    raise SystemExit(main())
