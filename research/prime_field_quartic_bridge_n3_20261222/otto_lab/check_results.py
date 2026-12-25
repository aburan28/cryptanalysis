#!/usr/bin/env python3
"""Verify frozen results.json, controls, and A/A replay/replicate for QUARTIC-ISOGENY-BRIDGE-N3-20261222."""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

def main() -> int:
    res = json.loads((ROOT / "results.json").read_text())
    rep = json.loads((ROOT / "results-aa-replicate.json").read_text())
    r1 = json.loads((ROOT / "results-aa-replay-1.json").read_text())
    r2 = json.loads((ROOT / "results-aa-replay-2.json").read_text())

    assert res["planted_ciani_all_ok"] is True, "Planted Ciani control failed"
    for p in res["planted_ciani"]:
        assert p["ok"] is True and p["aut_fq"] >= 4 and p["inv_fq"] >= 3 and p["has_v4_fq"] is True

    for row in res["quartic_audit"]:
        assert row["gcd_all_ok"] is True, f"gcd check failed at q={row['q']}"

    for row in res["ciani_census"]:
        assert row["smooth"] > 0

    r1["result"].pop("elapsed_ms", None)
    r2["result"].pop("elapsed_ms", None)
    assert r1 == r2, "A/A replay mismatch"

    prim_q5 = [r for r in res["quartic_audit"] if r["q"] == 5][0]
    rep_q5 = rep["result"]
    assert prim_q5["odd_any_nontriv"] == rep_q5["odd_any_nontriv"] or abs(
        prim_q5["odd_nontriv_fraction"] - rep_q5["odd_nontriv_fraction"]
    ) < 0.05

    odd_rows = {r["q"]: r for r in res["quartic_audit"] if r["q"] in (3, 5, 7)}
    falsifier_aut = any(r["odd_nontriv_fraction"] >= res["falsifier_threshold_aut_fraction"] for r in odd_rows.values())

    summary = {
        "planted_ciani_all_ok": res["planted_ciani_all_ok"],
        "odd_nontriv_frac_q3": odd_rows[3]["odd_nontriv_fraction"],
        "odd_nontriv_frac_q5": odd_rows[5]["odd_nontriv_fraction"],
        "odd_nontriv_frac_q7": odd_rows[7]["odd_nontriv_fraction"],
        "even_nontriv_frac_q3": odd_rows[3]["even_nontriv_fraction"],
        "even_nontriv_frac_q5": odd_rows[5]["even_nontriv_fraction"],
        "even_nontriv_frac_q7": odd_rows[7]["even_nontriv_fraction"],
        "ciani_slice_hits": sum(c["slice_a1_a2_zero"] for c in res["ciani_census"]),
        "falsifier_aut_triggered": falsifier_aut,
        "aa_replay_exact": True,
    }
    print(json.dumps(summary, indent=2))
    return 0

if __name__ == "__main__":
    sys.exit(main())
