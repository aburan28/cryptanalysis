"""Frozen P-192 pilot: propagate a residual through antipodal quartic secants.

Requires p192_horizontal_residual_completion.py beside this file. Output is
deterministic JSON on stdout; process resource observations go to stderr.
"""

from collections import Counter
import json
import resource
import sys
import time

import p192_horizontal_residual_completion as base


def opposite_sign_secant(first, second):
    """Intersect the quartic with the line through first and tau(second)."""
    x1, v1 = first
    x2, v2 = second
    assert v1 == v2 and x1 != x2 and v1 != 0
    flipped = (x2, -v2 % base.P)
    m = (flipped[1] - v1) * pow(x2 - x1, -1, base.P) % base.P
    t = (v1 - m * x1) % base.P
    assert m != 0
    q = base.divide_root(base.divide_root(base.quartic_line(m, t), x1), x2)
    c0, c1, c2 = q
    disc = (c1 * c1 - 4 * c2 * c0) % base.P
    square = base.root(disc)
    if square is None or disc == 0:
        return None
    inv = pow(2 * c2 % base.P, -1, base.P)
    x3 = (-c1 + square) * inv % base.P
    x4 = (-c1 - square) * inv % base.P
    if len({x1, x2, x3, x4}) != 4:
        return None
    third = (x3, (m * x3 + t) % base.P)
    fourth = (x4, (m * x4 + t) % base.P)
    row = base.verified_row((first, flipped, third, fourth))
    return row, (third, fourth)


def validate_chord(new_points, other):
    left = base.ec_add(base.elliptic(new_points[0]), base.elliptic(new_points[1]))
    x, y = base.elliptic(other)
    assert base.ec_add(left, (x, -y % base.P)) is None


def main():
    start = time.perf_counter()
    lifts = []
    for x in range(base.X_LIMIT):
        v = base.fourth_root(base.rhs(x))
        if v is not None:
            lifts.extend(((x, v), (x, -v % base.P)))
    seed = {base.elliptic(point) for point in lifts}
    assert len(seed) == 4946
    secants, panel = base.secant_panel(lifts)
    residuals = {}
    for _, third, fourth in secants:
        for point in (third, fourth):
            image = base.elliptic(point)
            assert image not in seed and image not in residuals
            residuals[image] = point
    assert len(residuals) == 7328

    horizontal = {}
    horizontal_rows = {}
    expanded = set(seed)
    companion_images = set()
    for image, point in sorted(residuals.items()):
        found = base.horizontal(point)
        if found is None:
            continue
        row, companions = found
        horizontal[image] = (row, companions)
        horizontal_rows[row] = base.row_map(row)
        for companion in companions:
            projected = base.elliptic(companion)
            companion_images.add(projected)
            expanded.add(projected)
    assert len(horizontal) == len(horizontal_rows) == 3661
    assert len(companion_images) == 7322 and len(expanded) == 12268

    original_rows = [base.row_map(row) for row, _, _ in secants]
    previous_rows = original_rows + list(horizontal_rows.values())
    fixed_before_rank, fixed_before_closed, _ = base.recombine(previous_rows, seed)
    expanded_before_rank, expanded_before_closed, _ = base.recombine(previous_rows, expanded)
    assert len(fixed_before_closed) == 0
    assert len(expanded_before_closed) == base.sparse_rank(expanded_before_closed) == 936

    prior_row_keys = {row for row, _, _ in secants} | set(horizontal_rows)
    anti_rows = {}
    anti_extra_frequency = Counter()
    attempts = accepted = duplicate_anti = duplicate_prior = 0
    for image, (_, companions) in sorted(horizontal.items()):
        original = residuals[image]
        for index, companion in enumerate(companions):
            attempts += 1
            found = opposite_sign_secant(original, companion)
            if found is None:
                continue
            row, new_points = found
            validate_chord(new_points, companions[1 - index])
            accepted += 1
            if row in anti_rows:
                duplicate_anti += 1
                continue
            if row in prior_row_keys:
                duplicate_prior += 1
                continue
            anti_rows[row] = base.row_map(row)
            for point in new_points:
                anti_extra_frequency[base.elliptic(point)] += 1

    combined_rows = previous_rows + list(anti_rows.values())
    fixed_rank, fixed_closed, fixed_zero = base.recombine(combined_rows, seed)
    expanded_rank, expanded_closed, expanded_zero = base.recombine(combined_rows, expanded)
    fixed_closed_rank = base.sparse_rank(fixed_closed)
    expanded_closed_rank = base.sparse_rank(expanded_closed)
    anti_extra = set(anti_extra_frequency)
    result = {
        "curve": "prime192v1", "x_limit": base.X_LIMIT,
        "pair_limit": base.PAIR_LIMIT, **panel,
        "original_residual_columns": len(residuals),
        "horizontal_rows": len(horizontal_rows),
        "horizontal_companion_columns": len(companion_images),
        "antipodal_attempts": attempts,
        "antipodal_accepted": accepted,
        "antipodal_duplicate_rows": duplicate_anti,
        "antipodal_duplicate_prior_rows": duplicate_prior,
        "antipodal_unique_rows": len(anti_rows),
        "antipodal_extra_columns": len(anti_extra),
        "antipodal_extra_private_columns": sum(f == 1 for f in anti_extra_frequency.values()),
        "antipodal_extra_original_overlap": len(anti_extra & residuals.keys()),
        "antipodal_extra_companion_overlap": len(anti_extra & companion_images),
        "antipodal_extra_seed_overlap": len(anti_extra & seed),
        "previous_combined_rows": len(previous_rows),
        "new_combined_rows": len(combined_rows),
        "fixed_base_columns": len(seed),
        "fixed_before_residual_rank": fixed_before_rank,
        "fixed_before_closed_rank": base.sparse_rank(fixed_before_closed),
        "fixed_residual_rank": fixed_rank,
        "fixed_residual_nullity": len(combined_rows) - fixed_rank,
        "fixed_closed_rows": len(fixed_closed),
        "fixed_closed_rank": fixed_closed_rank,
        "fixed_zero_recombinations": fixed_zero,
        "fixed_rank_gate": fixed_closed_rank + 1 >= len(seed),
        "expanded_base_columns": len(expanded),
        "expanded_before_residual_rank": expanded_before_rank,
        "expanded_before_closed_rank": base.sparse_rank(expanded_before_closed),
        "expanded_residual_rank": expanded_rank,
        "expanded_residual_nullity": len(combined_rows) - expanded_rank,
        "expanded_closed_rows": len(expanded_closed),
        "expanded_closed_rank": expanded_closed_rank,
        "expanded_zero_recombinations": expanded_zero,
        "expanded_rank_gate": expanded_closed_rank + 1 >= len(expanded),
        "fixed_closed_rows_sha256": base.digest_rows(fixed_closed),
        "expanded_closed_rows_sha256": base.digest_rows(expanded_closed),
    }
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))
    print(json.dumps({"elapsed_seconds": round(time.perf_counter() - start, 3),
                      "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss},
                     sort_keys=True), file=sys.stderr)


if __name__ == "__main__":
    main()
