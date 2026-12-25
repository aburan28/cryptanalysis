#!/usr/bin/env python3
"""Exact controls for merge-compatible partitions in a Wagner-style DLP tree."""

from collections import defaultdict
import json
from math import ceil, sqrt
from pathlib import Path
import random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from toy_jacobian import GenusTwo  # noqa: E402


PRIME = 31
SUBGROUP_ORDER = 179
BUCKET_COUNTS = (2, 4, 8, 16)
RANDOM_SEED = 0x5741474E4552


def enumerate_classes(curve):
    classes = []
    for serial in range(1 + curve.p + curve.p * curve.p):
        u = curve.monic_key(serial)
        classes.extend((u, v) for v in curve.v_choices(u))
    if len(classes) != len(set(classes)):
        raise AssertionError("class enumeration contains duplicates")
    return classes


def prime_subgroup(curve):
    classes = enumerate_classes(curve)
    if len(classes) % SUBGROUP_ORDER:
        raise AssertionError("the requested subgroup order does not divide #J")
    generator = next(
        element
        for element in classes
        if element != curve.identity
        and curve.mul(SUBGROUP_ORDER, element) == curve.identity
    )
    subgroup = [curve.mul(scalar, generator) for scalar in range(SUBGROUP_ORDER)]
    if len(set(subgroup)) != SUBGROUP_ORDER:
        raise AssertionError("the selected element does not generate the prime subgroup")
    return len(classes), generator, subgroup


def restricted_growth_partitions(size):
    """Yield every set partition as its canonical restricted-growth labels."""
    labels = [0] * size

    def visit(index, largest):
        if index == size:
            yield tuple(labels)
            return
        for label in range(largest + 2):
            labels[index] = label
            yield from visit(index + 1, max(largest, label))

    yield from visit(1, 0)


def merge_compatible(labels):
    """Whether the output cell of x+y is determined by the two input cells."""
    modulus = len(labels)
    product = {}
    for left in range(modulus):
        for right in range(modulus):
            key = labels[left], labels[right]
            output = labels[(left + right) % modulus]
            previous = product.setdefault(key, output)
            if previous != output:
                return False
    return True


def exact_partition_census(prime):
    compatible = []
    total = 0
    for labels in restricted_growth_partitions(prime):
        total += 1
        if merge_compatible(labels):
            sizes = [labels.count(label) for label in range(max(labels) + 1)]
            compatible.append(sizes)
    return {
        "prime": prime,
        "partitions": total,
        "merge_compatible": len(compatible),
        "compatible_block_sizes": compatible,
    }


def ambiguity_metrics(labels):
    """Count possible output cells for each ordered pair of nonempty input cells."""
    modulus = len(labels)
    outputs = defaultdict(set)
    bucket_sizes = defaultdict(int)
    for label in labels:
        bucket_sizes[label] += 1
    for left in range(modulus):
        for right in range(modulus):
            outputs[labels[left], labels[right]].add(labels[(left + right) % modulus])
    widths = sorted(map(len, outputs.values()))
    weighted = sum(
        bucket_sizes[left] * bucket_sizes[right] * len(values)
        for (left, right), values in outputs.items()
    )
    return {
        "used_buckets": len(bucket_sizes),
        "minimum": widths[0],
        "median": widths[len(widths) // 2],
        "maximum": widths[-1],
        "weighted_mean": weighted / (modulus * modulus),
    }


def coefficient(divisor, part, index):
    polynomial = divisor[part]
    return polynomial[index] if index < len(polynomial) else 0


def label_families(subgroup, buckets):
    rng = random.Random(RANDOM_SEED + buckets)
    random_labels = [index % buckets for index in range(SUBGROUP_ORDER)]
    rng.shuffle(random_labels)
    families = {
        "hidden_scalar_residue": [scalar % buckets for scalar in range(SUBGROUP_ORDER)],
        "hidden_scalar_interval": [
            min(buckets - 1, scalar * buckets // SUBGROUP_ORDER)
            for scalar in range(SUBGROUP_ORDER)
        ],
        "matched_random_balanced": random_labels,
    }
    for name, part, index in (
        ("mumford_u0", 0, 0),
        ("mumford_u1", 0, 1),
        ("mumford_v0", 1, 0),
        ("mumford_v1", 1, 1),
    ):
        families[name] = [coefficient(divisor, part, index) % buckets for divisor in subgroup]
    families["mumford_u_linear"] = [
        (coefficient(divisor, 0, 0) + 3 * coefficient(divisor, 0, 1)) % buckets
        for divisor in subgroup
    ]
    return families


def wagner_ledger(bits):
    rows = []
    for depth_log in range(1, ceil(2 * sqrt(bits)) + 1):
        list_log2 = bits / (depth_log + 1)
        rows.append({
            "depth_log2": depth_log,
            "leaf_lists_log2": depth_log,
            "list_length_log2": list_log2,
            "work_log2_model": depth_log + list_log2,
            "exponent_in_group_order": depth_log / bits + 1 / (depth_log + 1),
        })
    return min(rows, key=lambda row: row["work_log2_model"])


def main():
    curve = GenusTwo(PRIME)
    jacobian_order, generator, subgroup = prime_subgroup(curve)
    ambiguity = {}
    for buckets in BUCKET_COUNTS:
        ambiguity[str(buckets)] = {
            name: ambiguity_metrics(labels)
            for name, labels in label_families(subgroup, buckets).items()
        }
    result = {
        "schema": "prime-field-wagner-partition-control/v1",
        "question": "Can a computable coarse partition support exact or low-ambiguity Wagner merges on a prime-order Jacobian subgroup?",
        "group": {
            "curve": "y^2=x^5+16x^4+20x^3+14x^2+12x+4",
            "field_prime": PRIME,
            "jacobian_order": jacobian_order,
            "subgroup_order": SUBGROUP_ORDER,
            "generator": {"u": generator[0], "v": generator[1]},
        },
        "wagner_model": {str(bits): wagner_ledger(bits) for bits in (128, 256, 512, 1024)},
        "exact_prime_cycle_partitions": [exact_partition_census(prime) for prime in (5, 7)],
        "ambiguity": ambiguity,
        "scope": [
            "The hidden-scalar labels are oracle positive controls and are not computable from a DLP input.",
            "The Mumford and random rows are exhaustive on one 179-element toy subgroup; they are not an asymptotic lower bound.",
            "Wall time is not measured and no performance claim is made.",
        ],
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
