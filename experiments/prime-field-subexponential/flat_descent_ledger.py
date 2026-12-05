#!/usr/bin/env python3
"""Breadth and collision ledger for degree-one-to-degree-one descent."""

import json
from math import ceil, log2, sqrt


BIT_SIZES = (128, 256, 512, 1024, 2048, 4096)
GENERA = range(2, 8)


def depth_for_exponent(bits, genus, exponent):
    return ceil(exponent * bits / log2(genus))


def row(bits, genus):
    depth = ceil(sqrt(bits))
    log2_nodes_upper = (depth + 1) * log2(genus)
    node_exponent = min(1.0, log2_nodes_upper / bits)
    return {
        "genus": genus,
        "sqrt_log_p_depth": depth,
        "reachable_nodes_log2_upper": log2_nodes_upper,
        "reachable_nodes_log_p_upper": node_exponent,
        "random_target_miss_exponent": max(0.0, 1 - node_exponent),
        "birthday_depth": depth_for_exponent(bits, genus, 0.5),
        "birthday_work_log_p": 0.5,
        "full_coverage_depth": depth_for_exponent(bits, genus, 1.0),
        "full_coverage_work_log_p": 1.0,
    }


def main():
    print(json.dumps({
        "schema": "prime-field-flat-descent-ledger/v1",
        "model": "each unresolved degree-one atom yields at most g new degree-one atoms",
        "ledger": {
            str(bits): [row(bits, genus) for genus in GENERA]
            for bits in BIT_SIZES
        },
        "scope": [
            "The absence of a decreasing degree or norm is exact for degree-one-to-degree-one rewrites.",
            "Target-hit and birthday interpretations assume the explored atoms mix like random points in a Theta(p)-sized universe.",
            "A structured recursion with a new monotone invariant is not ruled out and would be a different mechanism.",
            "No wall time is measured and no performance claim is made.",
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
