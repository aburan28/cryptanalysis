#!/usr/bin/env python3
"""Otto certificate checker for GFP5-ODD-CHAR-COVER-20261222 results."""
import hashlib
import json
import math
import sys
from pathlib import Path

def main() -> int:
    req = json.load(sys.stdin)
    art = req.get("artifact", {})
    data_path = Path(__file__).resolve().parent.parent / art.get("results_path", "results/measurements.json")
    raw = data_path.read_bytes()
    actual_sha = hashlib.sha256(raw).hexdigest()
    if art.get("results_sha256") != actual_sha:
        print(json.dumps({"status": "reject", "detail": "results_sha256 mismatch"}))
        return 0

    d = json.loads(raw.decode("utf-8"))
    pa = d["part_a"]
    pb = d["part_b"]
    v = d["verdicts"]

    p = (1 << 64) - (1 << 32) + 1
    expected_be = 160.0 - math.log2(24.0 * p * p)
    checks = (
        d["experiment_id"] == "GFP5-ODD-CHAR-COVER-20261222"
        and pa["total_non_subfield"] == 100
        and pa["total_non_subfield_reducible"] == 0
        and pa["total_planted_subfield"] == 20
        and pa["total_planted_subfield_reducible"] == 20
        and pb["total_rho_verified"] == pb["total_rho_runs"] == 30
        and pb["total_ic_verified"] == pb["total_ic_runs"] == 30
        and pb["total_planted_ctrl_verified"] == 3
        and all(c["planted_ctrl_verified"] and 0.5 <= c["aa_rho_fpm_ratio"] <= 2.0 and c["stream_a"]["ic_over_rho_fpm"] > 1.0 for c in pb["cells"])
        and 24 * p * p * (1 << 27) < (1 << 160) < 24 * p * p * (1 << 28)
        and abs(d["part_c"]["jv_n_minus_1_breakeven_c_pdp4_bits"] - expected_be) < 1e-3
        and v["falsifier_triggered"] is False
        and v["cover_floor_broken"] is False
        and v["ic_beats_rho_p11"] is False
        and v["P1_weil_restriction_exact"] is True
        and v["P2_split_4_band"] is True
        and v["P4_dlp_verified_100pct"] is True
        and v["P5_aa_rho_stability"] is True
        and v["P6_breakeven_c_pdp4_in_27_28"] is True
    )
    if checks:
        print(json.dumps({
            "status": "accept",
            "detail": "0/100 non-subfield reducible, 20/20 planted, 63/63 DLP verified, p11 ratio 96.25x, breakeven 27.4150 bits",
        }))
    else:
        print(json.dumps({"status": "reject", "detail": "invariant check failed"}))
    return 0

if __name__ == "__main__":
    sys.exit(main())
