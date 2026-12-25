#!/usr/bin/env python3
"""Exhaustive differential-state ambiguity control on the order-179 fixture."""

from collections import defaultdict
import json

from wagner_partition_control import (
    BUCKET_COUNTS,
    PRIME,
    SUBGROUP_ORDER,
    GenusTwo,
    label_families,
    prime_subgroup,
)


def support_metrics(labels, carry_difference):
    outputs = defaultdict(set)
    occupancy = defaultdict(int)
    for left in range(SUBGROUP_ORDER):
        for right in range(SUBGROUP_ORDER):
            key = (labels[left], labels[right])
            if carry_difference:
                key += (labels[(left - right) % SUBGROUP_ORDER],)
            outputs[key].add(labels[(left + right) % SUBGROUP_ORDER])
            occupancy[key] += 1
    widths = sorted(len(values) for values in outputs.values())
    occupancies = sorted(occupancy.values())
    weighted = sum(
        occupancy[key] * len(values)
        for key, values in outputs.items()
    ) / (SUBGROUP_ORDER * SUBGROUP_ORDER)
    return {
        "keys": len(outputs),
        "pairs_per_key": {
            "minimum": occupancies[0],
            "median": occupancies[len(occupancies) // 2],
            "maximum": occupancies[-1],
        },
        "output_support": {
            "minimum": widths[0],
            "median": widths[len(widths) // 2],
            "maximum": widths[-1],
            "weighted_mean": weighted,
        },
    }


def main():
    curve = GenusTwo(PRIME)
    jacobian_order, generator, subgroup = prime_subgroup(curve)
    controls = {}
    for buckets in BUCKET_COUNTS:
        controls[str(buckets)] = {}
        for name, labels in label_families(subgroup, buckets).items():
            ordinary = support_metrics(labels, False)
            differential = support_metrics(labels, True)
            controls[str(buckets)][name] = {
                "ordinary": ordinary,
                "with_difference_bucket": differential,
                "weighted_support_ratio": (
                    differential["output_support"]["weighted_mean"]
                    / ordinary["output_support"]["weighted_mean"]
                ),
            }
    result = {
        "schema": "prime-field-wagner-differential-control/v1",
        "question": "Does carrying q(x-y) materially reduce the ambiguity of q(x+y) for computable Mumford-coordinate buckets?",
        "group": {
            "curve": "y^2=x^5+16x^4+20x^3+14x^2+12x+4",
            "field_prime": PRIME,
            "jacobian_order": jacobian_order,
            "subgroup_order": SUBGROUP_ORDER,
            "generator": {"u": generator[0], "v": generator[1]},
        },
        "controls": controls,
        "scope": [
            "Every ordered pair in one toy prime-order subgroup is included.",
            "Sparse differential keys can lower support mechanically; pairs-per-key and a matched random labeling expose that effect.",
            "Computing q(x-y) after choosing x and y does not provide a subquadratic lookup method; this control tests algebraic ambiguity only.",
            "No wall time is measured and no performance claim is made.",
        ],
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
