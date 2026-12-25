#!/usr/bin/env python3
"""Deterministic verifier for RES-JAC-SCALE-N3-N5-20261222 results.json."""
import json
import sys
from pathlib import Path


def main() -> int:
    results_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("../results.json")
    data = json.loads(results_path.read_text())

    assert data["experiment_id"] == "RES-JAC-SCALE-N3-N5-20261222"
    part_a = data["part_a_n3"]
    part_b = data["part_b_n5"]

    allowed_hyper_patterns = {
        "(1,1,3,3)",
        "(1,1,6)",
        "(1,3,3)",
        "(1,6)",
        "(2,3,3)",
        "(2,6)",
    }

    total_hyper_slice = 0
    for q in (5, 7, 11, 13):
        hk = f"q{q}_hyperelliptic"
        pqk = f"q{q}_plane_quartic"
        h = part_a[hk]
        pq = part_a[pqk]

        assert h["odd_match_curves"] == 0, f"{hk} has odd match"
        assert h["parity_violations"] == 0, f"{hk} has parity violation"
        assert h["hit_odd_targets"] == 0, f"{hk} hit odd target"
        assert set(h["slice_patterns"].keys()).issubset(allowed_hyper_patterns), (
            f"{hk} unexpected pattern: {set(h['slice_patterns'].keys())}"
        )
        assert sum(h["slice_patterns"].values()) == h["slice_a1a2_zero"]
        assert sum(h["match_patterns"].values()) == h["weil_matches"]
        total_hyper_slice += h["slice_a1a2_zero"]

        assert pq["even_match_curves"] > 0, f"{pqk} missing even matches"
        assert pq["odd_match_curves"] > 0, f"{pqk} missing odd matches"
        assert pq["hit_even_targets"] > 0 and pq["hit_odd_targets"] > 0
        assert pq["total_targets"] == pq["total_even_targets"] + pq["total_odd_targets"]
        assert abs(pq["slice_density"] - pq["slice_a1a2_zero"] / pq["samples"]) < 1e-7
        assert abs(h["slice_density"] - h["slice_a1a2_zero"] / h["samples"]) < 1e-7

    # Falsifier consistency
    fals = data["falsifier"]
    q13_dens = part_a["q13_plane_quartic"]["slice_density"]
    assert abs(fals["q13_quartic_slice_density"] - q13_dens) < 1e-7
    assert fals["parity_falsified_q11_q13"] is False
    assert fals["density_falsified_q13"] == (q13_dens > 0.01)
    assert fals["triggered"] == (
        fals["parity_falsified_q11_q13"] or fals["density_falsified_q13"]
    )

    # Part B checks
    g2 = part_b["q2_artin_schreier"]
    g3 = part_b["q3_hyperelliptic"]
    assert g2["samples"] == 100000
    assert g3["samples"] == 100000
    assert g2["a1_zero"] >= g2["a12_zero"] >= g2["a123_zero"] >= g2["slice_a1234_zero"]
    assert g3["a1_zero"] >= g3["a12_zero"] >= g3["a123_zero"] >= g3["slice_a1234_zero"]
    assert g2["weil_matches"] == 0
    assert g3["weil_matches"] > 0

    print(
        json.dumps(
            {
                "valid": True,
                "experiment_id": data["experiment_id"],
                "total_hyper_slice_curves_checked": total_hyper_slice,
                "all_hyper_patterns_in_4_partition_family": True,
                "q13_quartic_slice_density": q13_dens,
                "falsifier_triggered": fals["triggered"],
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
