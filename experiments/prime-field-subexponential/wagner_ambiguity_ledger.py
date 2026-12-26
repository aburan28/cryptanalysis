#!/usr/bin/env python3
"""Symbolic exponent ledger for ambiguous Wagner merge states."""

import json
from math import ceil, log2, sqrt


BIT_SIZES = (128, 256, 512, 1024, 2048)
POWER_DELTAS = (0.0, 0.25, 0.5, 0.75, 1.0)
CONSTANT_AMBIGUITIES = (1, 2, 4, 16)


def row(bits, depth, ambiguity_log2):
    bucket_log2 = bits / (depth + 1)
    work_log2 = depth + bucket_log2 + depth * ambiguity_log2
    return {
        "depth": depth,
        "bucket_log2": bucket_log2,
        "ambiguity_log2": ambiguity_log2,
        "work_log2": work_log2,
        "exponent_in_group_order": work_log2 / bits,
    }


def optimum(bits, ambiguity_log2_at_depth):
    candidates = [
        row(bits, depth, ambiguity_log2_at_depth(depth))
        for depth in range(1, ceil(3 * sqrt(bits)) + 1)
    ]
    return min(candidates, key=lambda item: item["work_log2"])


def main():
    result = {
        "schema": "prime-field-wagner-ambiguity-ledger/v1",
        "model": "log2(work)=a+n/(a+1)+a*log2(A)",
        "interpretation": {
            "a": "merge-tree depth",
            "n": "log2 of prime subgroup order",
            "B": "balanced bucket count with log2(B)=n/(a+1)",
            "A": "maximum carried merge-state ambiguity per level",
        },
        "constant_ambiguity": {},
        "power_ambiguity": {},
        "scope": [
            "This is a conditional operation-count model, not a construction of the required partition ladder.",
            "The A^a factor assumes every ambiguous continuation is retained and verified.",
            "No wall time is measured and no performance claim is made.",
        ],
    }
    for ambiguity in CONSTANT_AMBIGUITIES:
        result["constant_ambiguity"][str(ambiguity)] = {
            str(bits): optimum(bits, lambda _depth, value=ambiguity: log2(value))
            for bits in BIT_SIZES
        }
    for delta in POWER_DELTAS:
        result["power_ambiguity"][str(delta)] = {
            str(bits): optimum(
                bits,
                lambda depth, value=delta, size=bits: value * size / (depth + 1),
            )
            for bits in BIT_SIZES
        }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
