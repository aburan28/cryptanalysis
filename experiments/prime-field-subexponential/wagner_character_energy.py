#!/usr/bin/env python3
"""Frozen quadratic-character bucket energy control on public toy groups."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import statistics
import sys

from toy_jacobian import GenusTwo
from wagner_partition_control import coefficient
import wagner_bucket_energy as baseline
import wagner_differential_crossfield as prior


ROOT = Path(__file__).parent
SOURCE_SHA256 = {
    "wagner_differential_crossfield.py": "0c4932895acd9cc966a8bc3dab024b7110bf651f346cac5850ea3ba1461d054a",
    "wagner_partition_control.py": "5ceda2fbcc78636f88a23f9590985ea2fa6ef55939e826ebfaabe531ca074a1c",
    "toy_jacobian.py": "bcda4b8d773c537250df131b46e2b1117c5c1a95d19c425a3685cd2bd2062a9e",
    "wagner_bucket_energy.py": "db4a9564ec46fcd89bde62df4c073559b2ffda03fa682a5a8e37cb44fd378a98",
    "wagner_bucket_energy.json": "f91d2f8f5bc30295e800b43ece554944aea18e7fc05751c357ed4e09d266a5cd",
}
PROTOCOL = "wagner_character_energy_protocol.md"
BUCKETS = 8


def character_bit(value, prime):
    symbol = pow(value % prime, (prime - 1) // 2, prime)
    assert symbol in (0, 1, prime - 1)
    return int(symbol == prime - 1)


def character_labels(subgroup, prime):
    labels = []
    zero_inputs = [0, 0, 0]
    for divisor in subgroup:
        u0 = coefficient(divisor, 0, 0)
        u1 = coefficient(divisor, 0, 1)
        v0 = coefficient(divisor, 1, 0)
        v1 = coefficient(divisor, 1, 1)
        inputs = ((u0 + 1) % prime,
                  (u1 + 2 * v0 + 3) % prime,
                  (v1 + 3 * u0 + 5 * u1 + 7) % prime)
        bits = [character_bit(value, prime) for value in inputs]
        zero_inputs = [count + int(value == 0)
                       for count, value in zip(zero_inputs, inputs)]
        labels.append(bits[0] + 2 * bits[1] + 4 * bits[2])
    return labels, zero_inputs


def measure(labels):
    order = len(labels)
    rows = []
    for bucket in range(BUCKETS):
        indices = [i for i, label in enumerate(labels) if label == bucket]
        size = len(indices)
        counts = Counter((i + j) % order for i in indices for j in indices)
        assert sum(counts.values()) == size * size
        energy = sum(value * value for value in counts.values())
        rows.append({
            "bucket": bucket,
            "size": size,
            "sumset_size": len(counts),
            "ordered_pair_count": size * size,
            "energy": energy,
            "doubling_ratio": len(counts) / size if size else None,
            "normalized_energy": energy / size**3 if size else None,
        })
    nonempty = [row for row in rows if row["size"]]
    return {
        "buckets": rows,
        "nonempty_bucket_count": len(nonempty),
        "median_doubling_ratio": statistics.median(
            row["doubling_ratio"] for row in nonempty) if nonempty else None,
        "median_normalized_energy": statistics.median(
            row["normalized_energy"] for row in nonempty) if nonempty else None,
    }


def main():
    for name, expected in SOURCE_SHA256.items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == expected
    previous = json.loads((ROOT / "wagner_bucket_energy.json").read_text())
    previous_fixtures = {f["field_prime"]: f for f in previous["fixtures"]}
    results = []
    for fixture in prior.FIXTURES:
        prime = fixture["field_prime"]
        if prime not in (31, 53):
            continue
        order = fixture["subgroup_order"]
        curve = GenusTwo(prime)
        jacobian_order, generator, subgroup = prior.prime_subgroup(curve, order)
        assert len(set(subgroup)) == order
        print(f"subgroup-{prime}-verified", file=sys.stderr, flush=True)
        labels, zero_inputs = character_labels(subgroup, prime)
        families = baseline.labels_for(subgroup, prime, order)
        control_names = ("hidden_scalar_interval", "balanced_hash")
        controls = {name: measure(families[name]) for name in control_names}
        for name in control_names:
            prior_result = previous_fixtures[prime]["families"][name]
            assert controls[name]["buckets"] == prior_result["buckets"]
            assert controls[name]["median_doubling_ratio"] == prior_result["median_doubling_ratio"]
            assert controls[name]["median_normalized_energy"] == prior_result["median_normalized_energy"]
        results.append({
            "field_prime": prime,
            "jacobian_order": jacobian_order,
            "subgroup_order": order,
            "generator": {"u": generator[0], "v": generator[1]},
            "character_zero_inputs": zero_inputs,
            "families": {"quadratic_character": measure(labels), **controls},
        })
        print(f"character-energy-{prime}-computed", file=sys.stderr, flush=True)
    print(json.dumps({
        "protocol": PROTOCOL,
        "schema": "prime-field-wagner-character-energy/v1",
        "bucket_count": BUCKETS,
        "source_sha256": SOURCE_SHA256,
        "fixtures": results,
        "asymptotic_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
