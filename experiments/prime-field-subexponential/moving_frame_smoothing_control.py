#!/usr/bin/env python3
"""Exact covariance control for target-adaptive PGL2 factor bases."""

from itertools import combinations
import json


PRIME = 31
LOGGED_BASE = frozenset((0, 1, 2, 3))


def affine_pair_frame(first, second):
    inverse = pow(second - first, -1, PRIME)

    def transform(value):
        return (value - first) * inverse % PRIME

    return transform


def triple_frame(first, second, third):
    scale = (second - third) * pow(second - first, -1, PRIME) % PRIME

    def to_zero_one_infinity(value):
        denominator = (value - third) % PRIME
        if not denominator:
            return None
        return scale * (value - first) * pow(denominator, -1, PRIME) % PRIME

    def transform(value):
        intermediate = to_zero_one_infinity(value)
        if intermediate is None:
            return 2
        denominator = (intermediate + 1) % PRIME
        if not denominator:
            return None
        return 2 * intermediate * pow(denominator, -1, PRIME) % PRIME

    return transform


def image(transform, values):
    return frozenset(transform(value) for value in values)


def analyze_pairs():
    targets = list(combinations(range(PRIME), 2))
    fixed_display = frozenset((0, 1))
    adaptive_bases = set()
    adaptive_hits = 0
    covariance_hits = 0
    direct_logged_hits = 0
    for target_tuple in targets:
        target = frozenset(target_tuple)
        transform = affine_pair_frame(*target_tuple)
        transformed_target = image(transform, target)
        transformed_logged = image(transform, LOGGED_BASE)
        if transformed_target <= fixed_display:
            adaptive_hits += 1
        adaptive_bases.add(target)
        if transformed_target <= transformed_logged:
            covariance_hits += 1
        if target <= LOGGED_BASE:
            direct_logged_hits += 1
        if (transformed_target <= transformed_logged) != (target <= LOGGED_BASE):
            raise AssertionError("factor-base membership was not covariant")
    return {
        "target_degree": 2,
        "targets": len(targets),
        "adaptive_fixed_display_hits": adaptive_hits,
        "distinct_target_dependent_pullback_bases": len(adaptive_bases),
        "co_transformed_logged_base_hits": covariance_hits,
        "direct_logged_base_hits": direct_logged_hits,
    }


def analyze_triples():
    targets = list(combinations(range(PRIME), 3))
    fixed_display = frozenset((0, 1, 2))
    adaptive_bases = set()
    adaptive_hits = 0
    covariance_hits = 0
    direct_logged_hits = 0
    for target_tuple in targets:
        target = frozenset(target_tuple)
        transform = triple_frame(*target_tuple)
        transformed_target = image(transform, target)
        transformed_logged = image(transform, LOGGED_BASE)
        if transformed_target <= fixed_display:
            adaptive_hits += 1
        adaptive_bases.add(target)
        if transformed_target <= transformed_logged:
            covariance_hits += 1
        if target <= LOGGED_BASE:
            direct_logged_hits += 1
        if (transformed_target <= transformed_logged) != (target <= LOGGED_BASE):
            raise AssertionError("factor-base membership was not covariant")
    return {
        "target_degree": 3,
        "targets": len(targets),
        "adaptive_fixed_display_hits": adaptive_hits,
        "distinct_target_dependent_pullback_bases": len(adaptive_bases),
        "co_transformed_logged_base_hits": covariance_hits,
        "direct_logged_base_hits": direct_logged_hits,
    }


def main():
    print(json.dumps({
        "schema": "prime-field-moving-frame-smoothing-control/v1",
        "field_prime": PRIME,
        "logged_base": sorted(LOGGED_BASE),
        "panels": [analyze_pairs(), analyze_triples()],
        "scope": [
            "The control acts on abscissae in P1; it isolates coordinate covariance from curve-point and sign constraints.",
            "A fixed displayed base after an adaptive frame pulls back to a target-dependent unlogged base.",
            "A logged base can be transported through the frame, but then target membership is exactly invariant.",
            "No wall time is measured and no performance claim is made.",
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
