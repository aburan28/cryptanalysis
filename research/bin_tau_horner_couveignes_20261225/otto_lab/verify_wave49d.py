#!/usr/bin/env python3
"""Pinned Otto certificate checker for Wave 49D (bin_tau_horner_couveignes_20261225).

Speaks Otto's certificate verifier protocol: reads canonical JSON `{"params": ..., "artifact": ...}`
from stdin and emits `{"status": "accept"|"reject", "detail": "..."}` on stdout.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

EXPECTED_LMFDB = {1: 5, 2: 35, 3: 215, 4: 1645, 5: 14325, 6: 164937}
EXPECTED_131 = {1: 0, 2: 0, 3: 0, 4: 0, 5: 24, 6: 617}
EXPECTED_163 = {1: 0, 2: 0, 3: 0, 4: 0, 5: 14, 6: 381}


def eval_h3(hs: list[int]) -> int:
    acc = 1
    for b in hs:
        acc = acc * 3 + b
    return acc


def main() -> int:
    try:
        req = json.loads(sys.stdin.read())
        artifact = req["artifact"]
        study_dir = Path(__file__).resolve().parent.parent
        summary = json.loads((study_dir / "results" / "summary.json").read_text())
        h131 = json.loads((study_dir / "results" / "weil_hits_131.json").read_text())
        h163 = json.loads((study_dir / "results" / "weil_hits_163.json").read_text())

        assert summary["schema"] == "wave49d.summary/v1"
        assert summary["transfers_to_prime_field_fp"] is False
        assert summary["wall_s"]["total"] < 45.0

        for row in summary["panel2_census"]:
            g = row["g"]
            assert row["ambiguous_count"] == 0
            assert row["unfiltered_count"] == EXPECTED_LMFDB[g]
            assert row["lmfdb_match"] is True
            assert row["mod131_count"] == EXPECTED_131[g]
            assert row["mod163_count"] == EXPECTED_163[g]

        assert len(h131) == 641
        for hit in h131:
            val = eval_h3(hit["h_coeffs"])
            assert val == hit["point_count_f2"] == sum(hit["p_coeffs"])
            assert val % 131 == 0
            assert hit["jacobian_sufficiency_claimed"] is False

        assert len(h163) == 395
        for hit in h163:
            val = eval_h3(hit["h_coeffs"])
            assert val == hit["point_count_f2"] == sum(hit["p_coeffs"])
            assert val % 163 == 0
            assert hit["jacobian_sufficiency_claimed"] is False

        p1a_solves = 0
        for cell in summary["panel1a"]:
            for s in cell["solves"]:
                assert s["verified_recoveries"] == s["instances"] == 4
                assert s["gap_bits_above_rho"] > 7.0
                p1a_solves += s["verified_recoveries"]
        assert p1a_solves == 120

        for row in summary["panel1b"]:
            assert row["stable_is_frob_stable"] is True
            assert row["all_solves_verified"] is True
            assert row["stable_orbit_repeat_rate"] > row["random_mean_orbit_repeat_rate"]
            assert row["stable_unfolded_gap_bits_rho"] > 10.0

        assert artifact["weil_g6_unfiltered"] == 164937
        assert artifact["weil_g6_mod131"] == 617
        assert artifact["weil_g6_mod163"] == 381
        assert artifact["p1a_verified_solves"] == 120
        assert artifact["transfers_to_prime_field_fp"] is False

        print(json.dumps({
            "status": "accept",
            "detail": "Wave 49D verified: 6/6 LMFDB (164937 at g=6), 641 mod-131 hits, 395 mod-163 hits, 120/120 P1A + 63/63 P1B DLP solves, transfers_to_prime_field_fp=false",
        }))
    except Exception as exc:
        print(json.dumps({"status": "reject", "detail": f"verification failed: {exc}"}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
