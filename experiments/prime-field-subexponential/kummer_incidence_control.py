#!/usr/bin/env python3
"""Forward and reverse merge-incidence controls for Kummer-style labels."""

from collections import defaultdict
import json
from random import Random

from wagner_partition_control import (
    PRIME,
    SUBGROUP_ORDER,
    GenusTwo,
    coefficient,
    prime_subgroup,
)


COARSE_BUCKETS = (8, 16)
RANDOM_SEED = 0x4B554D4D4552494E


def scalar_interval_labels(bucket_count):
    return [
        min(bucket_count - 1, scalar * bucket_count // SUBGROUP_ORDER)
        for scalar in range(SUBGROUP_ORDER)
    ]


def kummer_interval_labels(bucket_count):
    orbit_count = (SUBGROUP_ORDER + 1) // 2
    return [
        min(bucket_count - 1, min(scalar, SUBGROUP_ORDER - scalar) * bucket_count // orbit_count)
        for scalar in range(SUBGROUP_ORDER)
    ]


def coarse_families(subgroup, bucket_count):
    rng = Random(RANDOM_SEED + bucket_count)
    random_labels = [index % bucket_count for index in range(SUBGROUP_ORDER)]
    rng.shuffle(random_labels)
    return {
        "hidden_scalar_interval": scalar_interval_labels(bucket_count),
        "hidden_kummer_interval": kummer_interval_labels(bucket_count),
        "matched_random_balanced": random_labels,
        "mumford_u0": [coefficient(divisor, 0, 0) % bucket_count for divisor in subgroup],
        "mumford_u1": [coefficient(divisor, 0, 1) % bucket_count for divisor in subgroup],
        "mumford_u_linear": [
            (coefficient(divisor, 0, 0) + 3 * coefficient(divisor, 0, 1)) % bucket_count
            for divisor in subgroup
        ],
    }


def incidence_metrics(labels):
    outputs = defaultdict(set)
    bucket_sizes = defaultdict(int)
    for label in labels:
        bucket_sizes[label] += 1
    for left in range(SUBGROUP_ORDER):
        for right in range(SUBGROUP_ORDER):
            outputs[labels[left], labels[right]].add(
                labels[(left + right) % SUBGROUP_ORDER]
            )
    reverse = defaultdict(set)
    for input_pair, values in outputs.items():
        for value in values:
            reverse[value].add(input_pair)
    forward_widths = sorted(len(values) for values in outputs.values())
    reverse_widths = sorted(len(values) for values in reverse.values())
    sizes = sorted(bucket_sizes.values())
    buckets = len(bucket_sizes)
    triples = sum(forward_widths)
    return {
        "buckets": buckets,
        "bucket_sizes": {
            "minimum": sizes[0],
            "median": sizes[len(sizes) // 2],
            "maximum": sizes[-1],
        },
        "forward_output_support": {
            "minimum": forward_widths[0],
            "median": forward_widths[len(forward_widths) // 2],
            "maximum": forward_widths[-1],
        },
        "reverse_input_pair_degree": {
            "minimum": reverse_widths[0],
            "median": reverse_widths[len(reverse_widths) // 2],
            "maximum": reverse_widths[-1],
            "maximum_over_buckets": reverse_widths[-1] / buckets,
        },
        "relation_triples": triples,
        "relation_density": triples / (buckets * buckets * buckets),
        "bucket_fraction_of_group": buckets / SUBGROUP_ORDER,
    }


def main():
    curve = GenusTwo(PRIME)
    jacobian_order, generator, subgroup = prime_subgroup(curve)
    exact_kummer = [min(scalar, SUBGROUP_ORDER - scalar) for scalar in range(SUBGROUP_ORDER)]
    coarse = {
        str(bucket_count): {
            name: incidence_metrics(labels)
            for name, labels in coarse_families(subgroup, bucket_count).items()
        }
        for bucket_count in COARSE_BUCKETS
    }
    print(json.dumps({
        "schema": "prime-field-kummer-incidence-control/v1",
        "question": "Does the two-valued Kummer law retain low forward and reverse incidence after a balanced computable coarsening?",
        "group": {
            "field_prime": PRIME,
            "jacobian_order": jacobian_order,
            "subgroup_order": SUBGROUP_ORDER,
            "generator": {"u": generator[0], "v": generator[1]},
        },
        "exact_kummer_orbit": incidence_metrics(exact_kummer),
        "coarse_partitions": coarse,
        "scope": [
            "The exact Kummer label is the scalar orbit {s,-s}; it models the computable J/{plus-or-minus 1} quotient but uses scalar indices in this census.",
            "Scalar and Kummer interval labels are oracle positive controls and are not DLP-computable.",
            "Mumford u is negation-invariant and therefore a computable coarse Kummer label.",
            "A useful Wagner layer additionally needs a nested construction and indexing algorithm; this control tests only its finite incidence prerequisites.",
            "No wall time is measured and no performance claim is made.",
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
