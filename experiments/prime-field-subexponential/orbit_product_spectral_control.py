#!/usr/bin/env python3
"""Frozen nonlinear orbit-product Fourier control on public toy Jacobians."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from toy_jacobian import GenusTwo
from wagner_partition_control import coefficient
from wagner_differential_crossfield import prime_subgroup


FIXTURES = ((31, 179), (53, 2719))
LENGTHS = (1, 2, 4, 8, 16)
CONTROL_KEYS = ("orbit-product-control-0", "orbit-product-control-1")


def base_value(point, prime):
    value = (coefficient(point, 0, 0) + 1) % prime
    if value == 0:
        return 0
    symbol = pow(value, (prime - 1) // 2, prime)
    assert symbol in (1, prime - 1)
    return 1 if symbol == 1 else -1


def eval_point(curve, point, shifts, length):
    """Evaluate solely from a Mumford point and public group shifts."""
    result = 1
    for shift in shifts[:length]:
        result *= base_value(curve.add(point, shift), curve.p)
    return result


def sequence_digest(sequence):
    return sha256(bytes(value + 1 for value in sequence)).hexdigest()


def spectrum(sequence):
    frequencies = np.abs(np.fft.fft(np.asarray(sequence, dtype=float))) / len(sequence)
    frequency = int(np.argmax(frequencies[1:])) + 1
    return {
        "max_nonzero_frequency": frequency,
        "max_nonzero_magnitude": float(frequencies[frequency]),
        "mean": float(np.mean(sequence)),
        "zero_fraction": sum(value == 0 for value in sequence) / len(sequence),
        "sequence_sha256": sequence_digest(sequence),
    }


def permute_preserving_histogram(sequence, prime, key):
    key_bytes = key.encode()
    order = sorted(
        range(len(sequence)),
        key=lambda index: sha256(
            key_bytes + prime.to_bytes(2, "big")
            + index.to_bytes(4, "big")
        ).digest(),
    )
    return [sequence[index] for index in order]


def scalar_orbit_product(sequence, length):
    order = len(sequence)
    return [
        int(np.prod([sequence[(index + (1 << j)) % order] for j in range(length)]))
        for index in range(order)
    ]


def fixture_row(prime, subgroup_order):
    curve = GenusTwo(prime)
    jacobian_order, generator, subgroup = prime_subgroup(curve, subgroup_order)
    base = [base_value(point, prime) for point in subgroup]
    shifts = [curve.mul(1 << j, generator) for j in range(max(LENGTHS))]
    controls = {
        key: permute_preserving_histogram(base, prime, key)
        for key in CONTROL_KEYS
    }
    assert all(sorted(values) == sorted(base) for values in controls.values())
    lengths = []
    for length in LENGTHS:
        candidate = [eval_point(curve, point, shifts, length) for point in subgroup]
        assert candidate == scalar_orbit_product(base, length)
        candidate_stats = spectrum(candidate)
        control_stats = {
            key: spectrum(scalar_orbit_product(values, length))
            for key, values in controls.items()
        }
        control_max = max(
            stats["max_nonzero_magnitude"] for stats in control_stats.values()
        )
        lengths.append({
            "length": length,
            "candidate": candidate_stats,
            "controls": control_stats,
            "candidate_over_max_control": (
                candidate_stats["max_nonzero_magnitude"] / control_max
                if control_max else None
            ),
        })
    return {
        "field_prime": prime,
        "jacobian_order": jacobian_order,
        "subgroup_order": subgroup_order,
        "generator": {"u": generator[0], "v": generator[1]},
        "base_histogram": {str(value): base.count(value) for value in (-1, 0, 1)},
        "base_sequence_sha256": sequence_digest(base),
        "lengths": lengths,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rows = [fixture_row(prime, order) for prime, order in FIXTURES]
    retained = [
        length for length in LENGTHS if length > 1 and all(
            next(row for row in fixture["lengths"] if row["length"] == length)
            ["candidate_over_max_control"] >= 4
            for fixture in rows
        )
    ]
    report = {
        "schema": "prime-field-nonlinear-orbit-product-control/v1",
        "prng": "none",
        "control_keys": CONTROL_KEYS,
        "numpy_version": np.__version__,
        "fixtures": rows,
        "retained_lengths": retained,
        "asymptotic_claimed": False,
    }
    args.out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "retained_lengths": retained,
        "ratios": {
            str(row["field_prime"]): [
                [item["length"], item["candidate_over_max_control"]]
                for item in row["lengths"]
            ] for row in rows
        },
    }, sort_keys=True))


if __name__ == "__main__":
    main()
