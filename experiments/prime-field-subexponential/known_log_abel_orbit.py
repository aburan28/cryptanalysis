#!/usr/bin/env python3
"""Exact short scalar-orbit intersections with the genus-two Abel curve."""

from collections import Counter
import json

from arity_four_height_control import FIXTURE_PRIMES, affine_points
from toy_jacobian import GenusTwo
from wagner_partition_control import enumerate_classes


def four_words(points):
    multiplicity = Counter(point["x"] for point in points)
    elementary = [1, 0, 0, 0, 0]
    for count in multiplicity.values():
        for degree in range(4, 0, -1):
            elementary[degree] += count * elementary[degree - 1]
    return len(multiplicity), elementary[4]


def fixture(prime):
    curve = GenusTwo(prime)
    points = affine_points(curve)
    by_class = {point["class"]: point for point in points}
    if len(by_class) != len(points):
        raise AssertionError("Abel points are not injective")
    jacobian_order = len(enumerate_classes(curve))
    rows = []
    for point in points:
        generator = point["class"]
        value = curve.identity
        hits = {}
        scalar_hits = 0
        for scalar in range(1, prime + 1):
            value = curve.add(value, generator)
            if value in by_class:
                scalar_hits += 1
                hits.setdefault(value, (scalar, by_class[value]))
        if generator not in hits or hits[generator][0] != 1:
            raise AssertionError("generator was not its first orbit hit")
        distinct_x, words = four_words([item[1] for item in hits.values()])
        rows.append({
            "generator_x": point["x"],
            "generator_y": point["y"],
            "scalar_hits": scalar_hits,
            "unique_affine_hits": len(hits),
            "distinct_x": distinct_x,
            "distinct_x_four_words": words,
            "first_hit_scalars": sorted(item[0] for item in hits.values()),
        })
    return {
        "prime": prime,
        "curve_coefficients": curve.coefficients,
        "jacobian_order": jacobian_order,
        "affine_abel_points": len(points),
        "orbit_prefix": f"1..{prime}",
        "group_additions": prime * len(points),
        "rows": rows,
        "summary": {
            "generators_with_four_distinct_x": sum(row["distinct_x"] >= 4 for row in rows),
            "generators_with_four_words_at_least_tenth_jacobian": sum(
                10 * row["distinct_x_four_words"] >= jacobian_order for row in rows
            ),
            "maximum_unique_affine_hits": max(row["unique_affine_hits"] for row in rows),
            "maximum_distinct_x": max(row["distinct_x"] for row in rows),
            "maximum_four_words": max(row["distinct_x_four_words"] for row in rows),
        },
    }


def main():
    result = {
        "protocol": "known_log_abel_orbit_protocol.md",
        "fixtures": [fixture(prime) for prime in FIXTURE_PRIMES],
        "algorithm_claimed": False,
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
