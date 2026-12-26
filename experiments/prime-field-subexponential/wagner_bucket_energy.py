#!/usr/bin/env python3
"""Frozen additive-energy diagnostic for existing toy Wagner buckets."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import statistics
import sys

from toy_jacobian import GenusTwo
from wagner_partition_control import coefficient
import wagner_differential_crossfield as prior


ROOT = Path(__file__).parent
SOURCE_SHA256 = {
    "wagner_differential_crossfield.py": "0c4932895acd9cc966a8bc3dab024b7110bf651f346cac5850ea3ba1461d054a",
    "wagner_partition_control.py": "5ceda2fbcc78636f88a23f9590985ea2fa6ef55939e826ebfaabe531ca074a1c",
    "toy_jacobian.py": "bcda4b8d773c537250df131b46e2b1117c5c1a95d19c425a3685cd2bd2062a9e",
}
PROTOCOL = "wagner_bucket_energy_protocol.md"
BUCKETS = 8


def marker(stage):
    print(stage, file=sys.stderr, flush=True)


def labels_for(subgroup, prime, order):
    ranks = sorted(range(order), key=lambda i: (
        sha256(f"bucket-energy/v1|{prime}|{i}".encode()).digest(), i))
    balanced = [0] * order
    for rank, scalar in enumerate(ranks):
        balanced[scalar] = rank % BUCKETS
    return {
        "hidden_scalar_interval": [min(7, i * BUCKETS // order) for i in range(order)],
        "balanced_hash": balanced,
        "mumford_u0": [coefficient(d, 0, 0) % BUCKETS for d in subgroup],
        "mumford_u1": [coefficient(d, 0, 1) % BUCKETS for d in subgroup],
        "mumford_u_linear": [
            (coefficient(d, 0, 0) + 3 * coefficient(d, 0, 1)) % BUCKETS
            for d in subgroup],
        "mumford_v0": [coefficient(d, 1, 0) % BUCKETS for d in subgroup],
        "mumford_v1": [coefficient(d, 1, 1) % BUCKETS for d in subgroup],
    }


def measure(labels):
    order = len(labels)
    rows = []
    for bucket in range(BUCKETS):
        indices = [i for i, label in enumerate(labels) if label == bucket]
        counts = Counter((i + j) % order for i in indices for j in indices)
        size = len(indices)
        assert size > 0 and sum(counts.values()) == size * size
        energy = sum(value * value for value in counts.values())
        rows.append({
            "bucket": bucket,
            "size": size,
            "sumset_size": len(counts),
            "ordered_pair_count": size * size,
            "energy": energy,
            "doubling_ratio": len(counts) / size,
            "normalized_energy": energy / size**3,
        })
    return {
        "buckets": rows,
        "median_doubling_ratio": statistics.median(row["doubling_ratio"] for row in rows),
        "median_normalized_energy": statistics.median(row["normalized_energy"] for row in rows),
    }


def main():
    for name, expected in SOURCE_SHA256.items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == expected
    results = []
    for fixture in prior.FIXTURES:
        prime = fixture["field_prime"]
        order = fixture["subgroup_order"]
        curve = GenusTwo(prime)
        jacobian_order, generator, subgroup = prior.prime_subgroup(curve, order)
        assert len(set(subgroup)) == order
        marker(f"subgroup-{prime}-verified")
        families = {name: measure(labels)
                    for name, labels in labels_for(subgroup, prime, order).items()}
        results.append({
            "field_prime": prime,
            "jacobian_order": jacobian_order,
            "subgroup_order": order,
            "generator": {"u": generator[0], "v": generator[1]},
            "families": families,
        })
        marker(f"bucket-energy-{prime}-computed")
    print(json.dumps({
        "protocol": PROTOCOL,
        "schema": "prime-field-wagner-bucket-energy/v1",
        "bucket_count": BUCKETS,
        "source_sha256": SOURCE_SHA256,
        "fixtures": results,
        "asymptotic_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
