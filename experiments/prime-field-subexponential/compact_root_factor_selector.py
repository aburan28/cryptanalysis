#!/usr/bin/env python3
"""Exact target distribution for compact split-root factor selectors."""

from collections import Counter
from itertools import combinations, product
import json
from math import comb

from toy_jacobian import GenusTwo
from wagner_partition_control import enumerate_classes


FIXTURES = ((31, 15), (53, 26), (61, 20))
FACTOR_DEGREES = (2, 3, 4)


def prime_factors(value):
    factors = set()
    candidate = 2
    while candidate * candidate <= value:
        if value % candidate == 0:
            factors.add(candidate)
            while value % candidate == 0:
                value //= candidate
        candidate += 1
    if value > 1:
        factors.add(value)
    return factors


def subgroup_generator(prime, order):
    if (prime - 1) % order:
        raise ValueError("order must divide p-1")
    return next(
        value for value in range(2, prime)
        if pow(value, order, prime) == 1
        and all(pow(value, order // q, prime) != 1 for q in prime_factors(order))
    )


def product_from_roots(curve, roots):
    result = (1,)
    for root in roots:
        result = curve.poly.mul(result, (-root % curve.p, 1))
    return result


def factor_degree(curve, group_roots, split_roots, split_poly, degree, jacobian_order):
    full_poly = (-1 % curve.p,) + (0,) * (len(group_roots) - 1) + (1,)
    factors = []
    target_counts = Counter()
    group_additions = 0
    for roots in combinations(split_roots, degree):
        selector = product_from_roots(curve, roots)
        if curve.poly.rem(split_poly, selector) or curve.poly.rem(full_poly, selector):
            raise AssertionError("selected polynomial failed divisibility")
        targets = []
        for ys in product(*(curve.roots(x) for x in roots)):
            value = curve.identity
            for x, y in zip(roots, ys, strict=True):
                value = curve.add(value, curve.point_divisor(x, y))
                group_additions += 1
            target_counts[value] += 1
            targets.append({"ys": ys, "jacobian_class": value})
        factors.append({"roots": roots, "u": selector, "signing_targets": targets})
    if len(factors) != comb(len(split_roots), degree):
        raise AssertionError("factor count mismatch")
    return {
        "degree": degree,
        "factor_count": len(factors),
        "full_factor_algebra_dimension": len(factors),
        "factor_division_tests": 2 * len(factors),
        "signings": sum(target_counts.values()),
        "group_additions": group_additions,
        "distinct_jacobian_targets": len(target_counts),
        "jacobian_order": jacobian_order,
        "target_hit_fraction": len(target_counts) / jacobian_order,
        "maximum_target_multiplicity": max(target_counts.values()),
        "target_multiplicity_histogram": dict(sorted(Counter(target_counts.values()).items())),
        "factors": factors,
    }


def fixture(prime, order):
    curve = GenusTwo(prime)
    generator = subgroup_generator(prime, order)
    group_roots = sorted({pow(generator, index, prime) for index in range(order)})
    if len(group_roots) != order:
        raise AssertionError("subgroup roots collided")
    split_roots = [x for x in group_roots if curve.roots(x)]
    split_poly = product_from_roots(curve, split_roots)
    jacobian_order = len(enumerate_classes(curve))
    return {
        "prime": prime,
        "curve_coefficients": curve.coefficients,
        "multiplicative_order": order,
        "multiplicative_generator": generator,
        "subgroup_roots": group_roots,
        "split_roots": split_roots,
        "split_root_polynomial": split_poly,
        "jacobian_order": jacobian_order,
        "degrees": [
            factor_degree(curve, group_roots, split_roots, split_poly, degree, jacobian_order)
            for degree in FACTOR_DEGREES if degree <= len(split_roots)
        ],
    }


def main():
    print(json.dumps({
        "protocol": "compact_root_factor_selector_protocol.md",
        "fixtures": [fixture(prime, order) for prime, order in FIXTURES],
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
