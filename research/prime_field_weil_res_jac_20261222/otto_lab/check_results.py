#!/usr/bin/env python3
"""Check frozen results.json and A/A controls for WEIL-RESTRICTION-JACOBIAN-CLASS-20261222."""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

def main() -> int:
    res = json.loads((ROOT / "results.json").read_text())
    rep = json.loads((ROOT / "results-aa-replicate.json").read_text())
    r1 = json.loads((ROOT / "results-aa-replay-1.json").read_text())
    r2 = json.loads((ROOT / "results-aa-replay-2.json").read_text())

    assert res["ec_all_targets_verified"] is True, "Not all EC target traces verified"
    assert res["controls"]["bielliptic_q3_ok"] is True
    assert res["controls"]["bielliptic_q5_ok"] is True

    r1["results"][0].pop("elapsed_ms", None)
    r2["results"][0].pop("elapsed_ms", None)
    assert r1 == r2, "A/A replay mismatch"

    prim_q5 = [c for c in res["census"] if c["n"] == 3 and c["q"] == 5 and c["family"] == "plane_quartic"][0]
    rep_q5 = rep["results"][0]
    assert prim_q5["matched_target_traces"] == rep_q5["matched_target_traces"], "A/A replicate mismatch"

    u = {row["q"]: row["fraction"] for row in res["n3_union"]}
    metrics = {
        "n3_union_q2_ppm": int(round(u[2] * 1_000_000)),
        "n3_union_q3_ppm": int(round(u[3] * 1_000_000)),
        "n3_union_q5_ppm": int(round(u[5] * 1_000_000)),
        "n3_union_q7_ppm": int(round(u[7] * 1_000_000)),
        "falsifier_triggered": res["falsifier_triggered"],
        "aa_replay_exact": True,
        "aa_replicate_trace_match": True,
    }
    print(json.dumps(metrics, indent=2))
    return 0

if __name__ == "__main__":
    sys.exit(main())
