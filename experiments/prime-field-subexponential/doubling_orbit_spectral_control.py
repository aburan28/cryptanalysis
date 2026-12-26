#!/usr/bin/env python3
"""Frozen doubling-orbit Fourier control on public toy Jacobians."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from toy_jacobian import GenusTwo
from wagner_differential_crossfield import prime_subgroup
from orbit_product_spectral_control import (
    FIXTURES,
    LENGTHS,
    base_value,
    permute_preserving_histogram,
    sequence_digest,
    spectrum,
)


ROOT = Path(__file__).parent
PRIOR_SHA256 = "da3118a19f67d1cf8049bc6b9fe41109e5ae8ab00b4e5f4ef00f6455bccf426b"
CONTROL_KEYS = ("doubling-orbit-control-0", "doubling-orbit-control-1")


def eval_point(curve, point, length):
    """Use only the input Mumford point and public Jacobian doubling."""
    result = 1
    current = point
    for _ in range(length):
        result *= base_value(current, curve.p)
        current = curve.add(current, current)
    return result


def scalar_orbit_product(sequence, length):
    order = len(sequence)
    return [
        int(np.prod([
            sequence[((1 << j) * index) % order]
            for j in range(length)
        ]))
        for index in range(order)
    ]


def fixture_row(prime, subgroup_order):
    curve = GenusTwo(prime)
    jacobian_order, generator, subgroup = prime_subgroup(curve, subgroup_order)
    base = [base_value(point, prime) for point in subgroup]
    controls = {
        key: permute_preserving_histogram(base, prime, key)
        for key in CONTROL_KEYS
    }
    assert all(sorted(values) == sorted(base) for values in controls.values())
    lengths = []
    for length in LENGTHS:
        candidate = [eval_point(curve, point, length) for point in subgroup]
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
    assert sha256((ROOT / "orbit_product_spectral_control.py").read_bytes()).hexdigest() == PRIOR_SHA256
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
        "schema": "prime-field-doubling-orbit-product-control/v1",
        "prng": "none",
        "control_keys": CONTROL_KEYS,
        "numpy_version": np.__version__,
        "prior_source_sha256": PRIOR_SHA256,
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
