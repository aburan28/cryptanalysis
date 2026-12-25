#!/usr/bin/env python3
"""Exact pair-line evaluator for the genus-two arity-four section family."""

import json
from collections import defaultdict
from fractions import Fraction
from itertools import combinations

from arity_four_height_control import (
    FIXTURE_PRIMES,
    affine_points,
    centered_height,
    section_children,
)
from toy_jacobian import GenusTwo
from wagner_partition_control import enumerate_classes


def fraction_row(value):
    return {"exact": str(value), "float": float(value)}


def derivative_at(curve, value):
    return sum(
        degree * coefficient * pow(value, degree - 1, curve.p)
        for degree, coefficient in enumerate(curve.coefficients)
        if degree
    ) % curve.p


def transformed_value(curve, target, point):
    """Return z_T(P), including the regular conjugate-point limit."""
    a, b = target["x"], target["y"]
    x, y = point["x"], point["y"]
    if x != a:
        return (y + b) * pow((x - a) % curve.p, -1, curve.p) % curve.p
    if y != (-b) % curve.p or b == 0:
        return None
    return -derivative_at(curve, a) * pow(2 * b % curve.p, -1, curve.p) % curve.p


def explicit_relations(curve, points, index_by_class, target):
    relations = set()
    parameters = {}
    for c in range(curve.p):
        for d in range(curve.p):
            children = section_children(curve, target, c, d)
            if children is None:
                continue
            relation = tuple(sorted(index_by_class[child[2]] for child in children))
            relations.add(relation)
            parameters[relation] = (c, d)
    if len(relations) != len(parameters):
        raise AssertionError("normalized sections produced duplicate relations")
    return relations, parameters


def implicit_relations(curve, points, index_by_class, target, seed_indices):
    transformed = []
    tangent_limits = 0
    for index in seed_indices:
        point = points[index]
        value = transformed_value(curve, target, point)
        if value is None:
            continue
        if point["x"] == target["x"]:
            tangent_limits += 1
        transformed.append((index, point["x"], value))

    buckets = defaultdict(set)
    pair_probes = 0
    for left, right in combinations(transformed, 2):
        if left[1] == right[1]:
            continue
        pair_probes += 1
        slope = (right[2] - left[2]) * pow((right[1] - left[1]) % curve.p, -1, curve.p)
        slope %= curve.p
        intercept = (left[2] - slope * left[1]) % curve.p
        buckets[(slope, intercept)].update((left[0], right[0]))

    relations = set()
    candidate_lines = 0
    rejected_lines = 0
    for (slope, intercept), support in buckets.items():
        if len({points[index]["x"] for index in support}) < 4:
            continue
        candidate_lines += 1
        children = section_children(curve, target, -slope % curve.p, -intercept % curve.p)
        if children is None:
            rejected_lines += 1
            continue
        relation = tuple(sorted(index_by_class[child[2]] for child in children))
        if all(index in seed_indices for index in relation):
            relations.add(relation)
        else:
            rejected_lines += 1
    return relations, {
        "pair_probes": pair_probes,
        "unique_line_keys": len(buckets),
        "candidate_four_point_lines": candidate_lines,
        "rejected_candidate_lines": rejected_lines,
        "tangent_limit_seed_points": tangent_limits,
    }


def fixture(prime):
    curve = GenusTwo(prime)
    points = affine_points(curve)
    index_by_class = {point["class"]: index for index, point in enumerate(points)}
    if len(index_by_class) != len(points):
        raise AssertionError("degree-one Abel classes were not distinct")
    heights = [centered_height(point["x"], prime) for point in points]

    exhaustive = []
    full_operator_pair_probes = 0
    full_operator_line_keys = 0
    tangent_limit_relations = 0
    weierstrass_targets = 0
    for target in points:
        if target["y"] == 0:
            weierstrass_targets += 1
        direct, parameters = explicit_relations(curve, points, index_by_class, target)
        implicit, stats = implicit_relations(
            curve, points, index_by_class, target, frozenset(range(len(points)))
        )
        if implicit != direct:
            raise AssertionError("full-universe implicit relation mismatch")
        tangent_limit_relations += sum(
            any(points[index]["x"] == target["x"] for index in relation)
            for relation in direct
        )
        full_operator_pair_probes += stats["pair_probes"]
        full_operator_line_keys += stats["unique_line_keys"]
        exhaustive.append(direct)

    threshold_rows = []
    for threshold in range(1, prime // 2 + 1):
        seed = frozenset(
            index for index, height in enumerate(heights) if height <= threshold
        )
        implicit_total = 0
        explicit_total = 0
        pair_probes = 0
        line_keys = 0
        candidate_lines = 0
        rejected_lines = 0
        for target_index, target in enumerate(points):
            expected = {
                relation
                for relation in exhaustive[target_index]
                if all(index in seed for index in relation)
            }
            actual, stats = implicit_relations(
                curve, points, index_by_class, target, seed
            )
            if actual != expected:
                raise AssertionError("height-seed implicit relation mismatch")
            explicit_total += len(expected)
            implicit_total += len(actual)
            pair_probes += stats["pair_probes"]
            line_keys += stats["unique_line_keys"]
            candidate_lines += stats["candidate_four_point_lines"]
            rejected_lines += stats["rejected_candidate_lines"]
        threshold_rows.append({
            "threshold": threshold,
            "seed_points": len(seed),
            "pair_probes_all_targets": pair_probes,
            "unique_line_keys_all_targets": line_keys,
            "candidate_four_point_lines_all_targets": candidate_lines,
            "rejected_candidate_lines_all_targets": rejected_lines,
            "explicit_seed_relations": explicit_total,
            "implicit_seed_relations": implicit_total,
            "exact_match": True,
        })

    return {
        "field_prime": prime,
        "jacobian_order": len(enumerate_classes(curve)),
        "affine_points": len(points),
        "targets": len(points),
        "weierstrass_targets": weierstrass_targets,
        "accepted_relations": sum(len(row) for row in exhaustive),
        "relations_using_tangent_limit": tangent_limit_relations,
        "full_operator_pair_probes": full_operator_pair_probes,
        "full_operator_unique_line_keys": full_operator_line_keys,
        "full_universe_exact_match": True,
        "thresholds": threshold_rows,
        "all_thresholds_exact_match": all(row["exact_match"] for row in threshold_rows),
    }


def exponent_ledger():
    rows = []
    for alpha in (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
        rows.append({
            "alpha": fraction_row(alpha),
            "pair_hash_query_exponent": fraction_row(2 * alpha),
            "four_word_capacity_exponent": fraction_row(4 * alpha),
            "mixing_mean_relation_exponent": fraction_row(4 * alpha - 2),
            "sparse_seed_linear_algebra_exponent": fraction_row(2 * alpha),
        })
    return {
        "rows": rows,
        "minimum_alpha_for_constant_mixing_coverage": fraction_row(Fraction(1, 2)),
        "minimum_charged_sparse_linear_algebra_exponent": fraction_row(Fraction(1)),
    }


def main():
    print(json.dumps({
        "schema": "prime-field-implicit-section-incidence/v1",
        "operator": "pair-line hashing of (x,(y+b)/(x-a)) with conjugate tangent limit",
        "fixtures": [fixture(prime) for prime in FIXTURE_PRIMES],
        "exponent_ledger": exponent_ledger(),
        "scope": [
            "The implicit and exhaustive relation sets are compared on every target and retained height seed.",
            "The pair-line evaluator uses only seed pairs and does not enumerate all p^2 section parameters.",
            "The coverage exponent is a capacity/mixing calculation, not an unconditional curve lower bound.",
            "No wall time is measured and no performance or faster-DLP claim is made.",
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
