#!/usr/bin/env python3
"""Cross-field replication of the eight-bucket differential-state signal."""

import json
from random import Random

from wagner_partition_control import coefficient, enumerate_classes
from toy_jacobian import GenusTwo


BUCKETS = 8
RANDOM_SEED = 0x43524F5353464945
FIXTURES = (
    {"field_prime": 11, "subgroup_order": 233},
    {"field_prime": 31, "subgroup_order": 179},
    {"field_prime": 53, "subgroup_order": 2719},
)


def prime_subgroup(curve, subgroup_order):
    classes = enumerate_classes(curve)
    if len(classes) % subgroup_order:
        raise AssertionError("subgroup order does not divide the Jacobian order")
    cofactor = len(classes) // subgroup_order
    generator = next(
        candidate
        for element in classes
        if (candidate := curve.mul(cofactor, element)) != curve.identity
        and curve.mul(subgroup_order, candidate) == curve.identity
    )
    subgroup = [curve.mul(scalar, generator) for scalar in range(subgroup_order)]
    if len(set(subgroup)) != subgroup_order:
        raise AssertionError("selected element does not generate the prime subgroup")
    return len(classes), generator, subgroup


def label_families(subgroup, prime, subgroup_order):
    rng = Random(RANDOM_SEED + prime)
    random_labels = [index % BUCKETS for index in range(subgroup_order)]
    rng.shuffle(random_labels)
    return {
        "hidden_scalar_interval": [
            min(BUCKETS - 1, scalar * BUCKETS // subgroup_order)
            for scalar in range(subgroup_order)
        ],
        "matched_random_balanced": random_labels,
        "mumford_u0": [coefficient(divisor, 0, 0) % BUCKETS for divisor in subgroup],
        "mumford_u1": [coefficient(divisor, 0, 1) % BUCKETS for divisor in subgroup],
        "mumford_u_linear": [
            (coefficient(divisor, 0, 0) + 3 * coefficient(divisor, 0, 1)) % BUCKETS
            for divisor in subgroup
        ],
        "mumford_v0": [coefficient(divisor, 1, 0) % BUCKETS for divisor in subgroup],
        "mumford_v1": [coefficient(divisor, 1, 1) % BUCKETS for divisor in subgroup],
    }


def metrics(labels):
    order = len(labels)
    ordinary_masks = [0] * (BUCKETS * BUCKETS)
    ordinary_counts = [0] * (BUCKETS * BUCKETS)
    differential_masks = [0] * (BUCKETS * BUCKETS * BUCKETS)
    differential_counts = [0] * (BUCKETS * BUCKETS * BUCKETS)
    for left in range(order):
        left_label = labels[left]
        for right in range(order):
            right_label = labels[right]
            output_bit = 1 << labels[(left + right) % order]
            ordinary_key = left_label * BUCKETS + right_label
            differential_key = ordinary_key * BUCKETS + labels[(left - right) % order]
            ordinary_masks[ordinary_key] |= output_bit
            ordinary_counts[ordinary_key] += 1
            differential_masks[differential_key] |= output_bit
            differential_counts[differential_key] += 1

    def summarize(masks, counts):
        occupied = [(mask.bit_count(), count) for mask, count in zip(masks, counts) if count]
        widths = sorted(width for width, _count in occupied)
        occupancies = sorted(count for _width, count in occupied)
        weighted = sum(width * count for width, count in occupied) / (order * order)
        return {
            "keys": len(occupied),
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

    ordinary = summarize(ordinary_masks, ordinary_counts)
    differential = summarize(differential_masks, differential_counts)
    return {
        "ordinary": ordinary,
        "with_difference_bucket": differential,
        "weighted_support_ratio": (
            differential["output_support"]["weighted_mean"]
            / ordinary["output_support"]["weighted_mean"]
        ),
    }


def main():
    results = []
    for fixture in FIXTURES:
        prime = fixture["field_prime"]
        subgroup_order = fixture["subgroup_order"]
        curve = GenusTwo(prime)
        jacobian_order, generator, subgroup = prime_subgroup(curve, subgroup_order)
        results.append({
            "field_prime": prime,
            "jacobian_order": jacobian_order,
            "subgroup_order": subgroup_order,
            "generator": {"u": generator[0], "v": generator[1]},
            "families": {
                name: metrics(labels)
                for name, labels in label_families(subgroup, prime, subgroup_order).items()
            },
        })
    print(json.dumps({
        "schema": "prime-field-wagner-differential-crossfield/v1",
        "bucket_count": BUCKETS,
        "fixtures": results,
        "scope": [
            "Every ordered pair is included in each of three prime-order subgroups.",
            "The order-179 fixture is the discovery set; orders 233 and 2719 are independent replications.",
            "The hidden-scalar interval is an oracle positive control and is not DLP-computable.",
            "Computing q(x-y) after selecting a pair does not solve the lookup obstruction.",
            "No wall time is measured and no performance claim is made.",
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
