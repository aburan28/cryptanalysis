#!/usr/bin/env python3
"""Pinned Otto verifier for FP6-JV-WALK-AND-TESKE-20261222.

Re-checks every invariant of data/summary.json, data/census.json, and data/bench.json
directly from the recorded experiment artifacts.
"""
import json
import sys
from pathlib import Path


def main() -> int:
    data_dir = Path(__file__).resolve().parent.parent / "data"
    census = json.loads((data_dir / "census.json").read_text())
    bench = json.loads((data_dir / "bench.json").read_text())
    summary = json.loads((data_dir / "summary.json").read_text())

    # 1. Exact blind DLP verification across all rows
    assert len(bench) == 27, f"expected 27 bench rows, got {len(bench)}"
    for row in bench:
        assert row["jv_verified"] is True, f"JV failed: {row}"
        assert row["rho_verified"] is True, f"Rho failed: {row}"
        assert row["jv_total_fpm"] == row["walk_fpm"] + row["sieve_fpm"] + row["la_fpm"]
        if row["arm"] == "main":
            assert row["d_walk"] >= 1, f"main row must have d_walk >= 1: {row}"
        if row["arm"] == "planted_d0":
            assert row["d_walk"] == 0, f"planted row must have d_walk == 0: {row}"

    # 2. Census totals & falsifier recomputation
    total_full2 = sum(c["full2_vertices_total"] for c in census)
    total_gt4 = sum(c["full2_gt4_count"] for c in census)
    frac_gt4 = total_gt4 / total_full2
    assert total_full2 == summary["total_full2_weak_class"]
    assert total_gt4 == summary["total_full2_d_gt4"]
    assert abs(frac_gt4 - summary["frac_d_gt4"]) < 1e-5

    main_rows = [r for r in bench if r["arm"] == "main"]
    mean_ws = sum(r["walk_over_sieve"] for r in main_rows) / len(main_rows)
    assert abs(mean_ws - summary["mean_walk_over_sieve"]) < 1e-5

    teske_dist = frac_gt4 >= 0.10
    teske_cost = mean_ws > 0.10
    jv_beats_pge11 = False
    for p in (7, 11, 13):
        pr = [r for r in main_rows if r["p"] == p]
        m_jv = sum(r["jv_total_fpm"] for r in pr) / len(pr)
        m_rho = sum(r["rho_fpm"] for r in pr) / len(pr)
        if p >= 11 and m_jv < m_rho:
            jv_beats_pge11 = True
        sp = summary["per_prime_main"][str(p)]
        assert abs(m_jv - sp["mean_jv_total_fpm"]) < 1e-1
        assert abs(m_rho - sp["mean_rho_fpm"]) < 1e-1

    assert teske_dist == summary["teske_dist_triggered"]
    assert teske_cost == summary["teske_cost_triggered"]
    assert jv_beats_pge11 == summary["jv_beats_rho_pge11"]
    assert (teske_dist or teske_cost or jv_beats_pge11) == summary["falsifier_triggered"]
    print("OK: all FP6-JV-WALK-AND-TESKE-20261222 invariants verified.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
