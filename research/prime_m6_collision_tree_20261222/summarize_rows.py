#!/usr/bin/env python3
"""Derive display rows from frozen Rust JSON; no curve or solver arithmetic."""

import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).parent


def fops(cost):
    return cost["add"] + cost["mul"] + cost["sqr"]


def row(p):
    candidate = json.loads((HERE / f"candidate-{p}.json").read_text())
    audit = json.loads((HERE / f"audit-{p}.json").read_text())
    assert candidate["curve"]["p"] == p
    assert audit["source_hit_agreement"] == len(candidate["sources"]) == 8
    assert audit["eligible_source_hits"] > 0
    n = len(candidate["base"])
    r = candidate["curve"]["r"]
    setup = fops(candidate["base_cost"]) + fops(candidate["table_cost"])
    setup += fops(candidate["rejected_source_cost"])
    query_total = sum(fops(s["cost"]) for s in candidate["sources"])
    support_num = audit["eligible_source_hits"]
    support_den = audit["eligible_source_count"]
    projection = Fraction(setup, 1) + Fraction(
        n * query_total * support_den, 8 * support_num
    )
    rho = fops(audit["rho_cost"])
    return {
        "p": p,
        "r": r,
        "n": n,
        "canonical_triples": candidate["canonical_triples"],
        "distinct_full_sums": candidate["distinct_full_sums"],
        "collision_excess": candidate["collision_excess"],
        "pair_prefix_nodes": candidate["pair_prefix_nodes"],
        "witness_edges": candidate["witness_edges"],
        "allocated_payload_bytes": candidate["allocated_payload_bytes"],
        "peak_rss_bytes": candidate["peak_rss_bytes"],
        "sample_hits": sum(s["hit"] for s in candidate["sources"]),
        "support_num": support_num,
        "support_den": support_den,
        "support_probability": support_num / support_den,
        "setup_fops": setup,
        "query_eight_fops": query_total,
        "query_mean_fops": query_total / 8,
        "cold_eight_fops": setup + query_total,
        "optimistic_n_row_fraction": [projection.numerator, projection.denominator],
        "optimistic_n_row_fops": float(projection),
        "rho_fops": rho,
        "optimistic_over_rho": float(projection) / rho,
        "optimistic_over_sqrt_r": float(projection) / math.sqrt(r),
        "rho_steps": audit["rho_steps"],
        "rho_restarts": audit["rho_restarts"],
        "independent_group_checks": audit["independent_group_checks"],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("panel", choices=["development", "holdout", "all"])
    args = parser.parse_args()
    panels = {
        "development": [1019, 4007, 16067],
        "holdout": [64007],
        "all": [1019, 4007, 16067, 64007],
    }
    data = {
        "schema": "m6-collision-derived-rows/v1",
        "panel": args.panel,
        "formula": "setup_fops + n * (query_eight_fops / 8) * (support_den / support_num)",
        "row_rank_assumption": "n independent relations granted; not verified",
        "rows": [row(p) for p in panels[args.panel]],
    }
    print(json.dumps(data, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
