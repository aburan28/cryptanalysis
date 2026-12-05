#!/usr/bin/env python3
"""Exact height-contraction control and long-sum capacity ledger."""

import json
from itertools import combinations
from math import ceil, exp, log, sqrt

from toy_jacobian import GenusTwo
from wagner_partition_control import enumerate_classes


FIXTURE_PRIMES = (11, 31, 53, 61)
GENERA = range(2, 8)
ARITIES = (3, 4, 8, 16)
BIT_SIZES = (128, 256, 512, 1024, 2048, 4096)


def centered_height(x, prime):
    return min(x, prime - x)


def affine_points(curve):
    return [
        {"x": x, "y": y, "class": curve.point_divisor(x, y)}
        for x in range(curve.p)
        for y in curve.roots(x)
    ]


def threshold_row(curve, points, jacobian_order, threshold):
    children = [point for point in points if centered_height(point["x"], curve.p) <= threshold]
    child_classes = {point["class"] for point in children}
    target_classes = {point["class"] for point in points}
    sums = set()
    admitted = 0
    for left, middle, right in combinations(children, 3):
        if len({left["x"], middle["x"], right["x"]}) != 3:
            continue
        admitted += 1
        sums.add(curve.add(curve.add(left["class"], middle["class"]), right["class"]))

    outside = [point["class"] for point in points if point["class"] not in child_classes]
    all_hits = sum(target in sums for target in target_classes)
    outside_hits = sum(target in sums for target in outside)
    load = admitted / jacobian_order
    reference = 1.0 - exp(-load)
    observed = outside_hits / len(outside) if outside else None
    return {
        "threshold": threshold,
        "child_points": len(children),
        "admitted_distinct_x_triples": admitted,
        "distinct_sum_classes": len(sums),
        "triple_load_per_jacobian_class": load,
        "degree_one_targets": len(target_classes),
        "degree_one_targets_reached": all_hits,
        "degree_one_targets_outside_child_set": len(outside),
        "outside_targets_reached": outside_hits,
        "outside_coverage_fraction": observed,
        "mixing_reference_fraction": reference,
        "observed_over_reference": (
            observed / reference if observed is not None and reference else None
        ),
    }


def first_row(rows, predicate):
    return next((row for row in rows if predicate(row)), None)


def exact_fixture(prime):
    curve = GenusTwo(prime)
    points = affine_points(curve)
    jacobian_order = len(enumerate_classes(curve))
    rows = [
        threshold_row(curve, points, jacobian_order, threshold)
        for threshold in range(1, prime // 2 + 1)
    ]
    half_coverage = first_row(
        rows,
        lambda row: row["outside_coverage_fraction"] is not None
        and row["outside_coverage_fraction"] >= 0.5,
    )
    constant_load = first_row(
        rows, lambda row: row["triple_load_per_jacobian_class"] >= 1.0
    )
    low_load_excess = [
        row for row in rows
        if row["triple_load_per_jacobian_class"] <= 0.1
        and row["observed_over_reference"] is not None
        and row["observed_over_reference"] >= 2.0
    ]
    return {
        "field_prime": prime,
        "jacobian_order": jacobian_order,
        "affine_rational_points": len(points),
        "rows": rows,
        "first_half_outside_coverage": half_coverage,
        "first_unit_triple_load": constant_load,
        "low_load_twofold_excess_rows": len(low_load_excess),
    }


def arity_capacity():
    return {
        str(genus): [
            {
                "arity": arity,
                "minimum_factor_base_exponent_alpha": genus / arity,
                "feasible_with_degree_one_base_of_size_at_most_p": genus <= arity,
            }
            for arity in ARITIES
        ]
        for genus in GENERA
    }


def long_sum_row(bits, genus):
    log_p = bits * log(2.0)
    alpha = sqrt(log(log_p) / log_p)
    arity = ceil(genus / alpha)
    return {
        "genus": genus,
        "factor_base_log_p_exponent": alpha,
        "minimum_capacity_arity": arity,
        "capacity_product_k_alpha": arity * alpha,
        "solver_cost_log_p_exponent": {
            "exp_k": arity / log_p,
            "exp_k_squared": arity ** 2 / log_p,
            "exp_k_cubed": arity ** 3 / log_p,
        },
    }


def main():
    print(json.dumps({
        "schema": "prime-field-small-coordinate-descent/v1",
        "exact_genus_two_controls": [exact_fixture(prime) for prime in FIXTURE_PRIMES],
        "fixed_arity_capacity": arity_capacity(),
        "l_half_long_sum_ledger": {
            str(bits): [long_sum_row(bits, genus) for genus in GENERA]
            for bits in BIT_SIZES
        },
        "scope": [
            "Exact controls enumerate unordered triples with pairwise distinct abscissae.",
            "Outside-base coverage removes direct target reuse and inverse-pair padding.",
            "The mixing reference is a comparison model, not an asymptotic theorem.",
            "The capacity inequality B^k >= p^(g+o(1)) is necessary for positive-density group coverage but is not a solver lower bound.",
            "The exp(k^j) rows are hypothetical cost conversions and do not assert that a complete small-root circuit solver exists.",
            "No wall time is measured and no performance or subexponential claim is made.",
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
