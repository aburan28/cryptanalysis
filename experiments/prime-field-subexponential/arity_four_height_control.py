#!/usr/bin/env python3
"""Exhaustive arity-four height descent on toy genus-two Jacobians."""

import json
from math import exp, sqrt

from toy_jacobian import GenusTwo
from wagner_partition_control import enumerate_classes


FIXTURE_PRIMES = (11, 31, 53, 61)


def centered_height(value, prime):
    return min(value, prime - value)


def affine_points(curve):
    return [
        {"x": x, "y": y, "class": curve.point_divisor(x, y)}
        for x in range(curve.p)
        for y in curve.roots(x)
    ]


def product_from_roots(curve, roots):
    result = (1,)
    for root in roots:
        result = curve.poly.mul(result, (-root % curve.p, 1))
    return result


def section_children(curve, target, c, d):
    """Return the four zeros of (y+b)/(x-a)+c*x+d, or None."""
    a, b = target["x"], target["y"]
    x_minus_a = (-a % curve.p, 1)
    affine_term = curve.poly.mul(x_minus_a, (d, c))
    numerator_term = curve.poly.add((b,), affine_term)
    norm = curve.poly.sub(
        curve.poly.mul(numerator_term, numerator_term), curve.coefficients
    )
    quotient = curve.poly.exact_quotient(norm, x_minus_a)
    quartic = curve.poly.monic(quotient)
    if len(quartic) != 5:
        return None
    roots = tuple(x for x in range(curve.p) if curve.poly.evaluate(quartic, x) == 0)
    if len(roots) != 4 or product_from_roots(curve, roots) != quartic:
        return None

    children = []
    total = curve.identity
    for x in roots:
        y = (-b - (x - a) * (c * x + d)) % curve.p
        if y * y % curve.p != curve.f(x):
            raise AssertionError("section root did not reconstruct a curve point")
        divisor = curve.point_divisor(x, y)
        children.append((x, y, divisor))
        total = curve.add(total, divisor)
    if total != target["class"]:
        raise AssertionError("accepted section failed direct Jacobian replay")
    return tuple(children)


def distinct_x_words(points, threshold, prime):
    multiplicities = {}
    for point in points:
        if centered_height(point["x"], prime) <= threshold:
            multiplicities[point["x"]] = multiplicities.get(point["x"], 0) + 1
    elementary = [1, 0, 0, 0, 0]
    for multiplicity in multiplicities.values():
        for degree in range(4, 0, -1):
            elementary[degree] += elementary[degree - 1] * multiplicity
    return elementary[4], len(multiplicities)


def closure_size(decompositions, heights, seed_height):
    reached = {index for index, height in enumerate(heights) if height <= seed_height}
    changed = True
    while changed:
        changed = False
        for target, choices in enumerate(decompositions):
            if target in reached:
                continue
            if any(all(child in reached for child in choice) for choice in choices):
                reached.add(target)
                changed = True
    return len(reached)


def fixture(prime):
    curve = GenusTwo(prime)
    points = affine_points(curve)
    index_by_class = {point["class"]: index for index, point in enumerate(points)}
    if len(index_by_class) != len(points):
        raise AssertionError("degree-one Abel classes were not distinct")
    heights = [centered_height(point["x"], prime) for point in points]
    decompositions = []
    target_rows = []
    accepted_relations = 0

    for target in points:
        choices = []
        seen = set()
        best = None
        split_sections = 0
        strict_sections = 0
        for c in range(prime):
            for d in range(prime):
                children = section_children(curve, target, c, d)
                if children is None:
                    continue
                split_sections += 1
                child_indices = tuple(sorted(index_by_class[child[2]] for child in children))
                if child_indices in seen:
                    raise AssertionError("normalized sections produced a duplicate divisor")
                seen.add(child_indices)
                choices.append(child_indices)
                maximum = max(heights[index] for index in child_indices)
                candidate = (maximum, child_indices)
                if best is None or candidate < best:
                    best = candidate
                if maximum < centered_height(target["x"], prime):
                    strict_sections += 1
        accepted_relations += split_sections
        decompositions.append(tuple(choices))
        target_rows.append({
            "x": target["x"],
            "y": target["y"],
            "target_height": centered_height(target["x"], prime),
            "split_sections": split_sections,
            "strictly_contracting_sections": strict_sections,
            "minimum_child_max_height": None if best is None else best[0],
            "best_children": None if best is None else [
                {"x": points[index]["x"], "y": points[index]["y"]}
                for index in best[1]
            ],
        })

    jacobian_order = len(enumerate_classes(curve))
    threshold_rows = []
    for threshold in range(1, prime // 2 + 1):
        child_points = sum(height <= threshold for height in heights)
        candidate_words, child_abscissae = distinct_x_words(points, threshold, prime)
        direct_counts = [
            sum(max(heights[child] for child in choice) <= threshold for choice in choices)
            for choices in decompositions
        ]
        outside = [index for index, height in enumerate(heights) if height > threshold]
        outside_reached = sum(direct_counts[index] > 0 for index in outside)
        load = candidate_words / jacobian_order
        threshold_rows.append({
            "threshold": threshold,
            "threshold_over_sqrt_p": threshold / sqrt(prime),
            "child_points": child_points,
            "child_abscissae": child_abscissae,
            "candidate_distinct_x_words": candidate_words,
            "capacity_load_per_jacobian_class": load,
            "mixing_reference_per_target": 1.0 - exp(-load),
            "direct_relations": sum(direct_counts),
            "outside_targets": len(outside),
            "outside_targets_reached_directly": outside_reached,
            "recursive_closure_targets": closure_size(decompositions, heights, threshold),
        })

    full_closure = next(
        (row for row in threshold_rows if row["recursive_closure_targets"] == len(points)),
        None,
    )
    strict_targets = sum(row["strictly_contracting_sections"] > 0 for row in target_rows)
    return {
        "field_prime": prime,
        "jacobian_order": jacobian_order,
        "affine_rational_points": len(points),
        "normalized_sections_tested": len(points) * prime * prime,
        "accepted_split_relations": accepted_relations,
        "targets_with_a_strict_contraction": strict_targets,
        "first_full_recursive_closure": full_closure,
        "falsifier_threshold": 0.5 * sqrt(prime),
        "falsifier_passed": (
            full_closure is not None and full_closure["threshold"] < 0.5 * sqrt(prime)
        ),
        "targets": target_rows,
        "thresholds": threshold_rows,
    }


def main():
    fixtures = [fixture(prime) for prime in FIXTURE_PRIMES]
    print(json.dumps({
        "schema": "prime-field-arity-four-height/v1",
        "section_family": "(y+b)/(x-a) + c*x + d for (c,d) in F_p^2",
        "fixtures": fixtures,
        "larger_fixture_falsifier_passed": all(
            row["falsifier_passed"] for row in fixtures if row["field_prime"] in (53, 61)
        ),
        "scope": [
            "Every normalized section parameter pair is tested for every rational affine target.",
            "Every accepted split quartic has distinct roots and is replayed in the source Jacobian.",
            "Recursive closure is the least fixed point from the stated height seed set.",
            "The mixing row is a comparison model, not an asymptotic theorem.",
            "No wall time is measured and no performance or faster-DLP claim is made.",
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
