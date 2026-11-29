"""Frozen P-192 panel with a factor base made of complete horizontal fibers.

Requires p192_horizontal_residual_completion.py beside this file.
Deterministic counts go to stdout; wall time and RSS go to stderr.
"""

from collections import Counter
import json
import resource
import sys
import time

import p192_horizontal_residual_completion as base

FIBER_LIMIT = 1648


def select_fibers():
    fibers = []
    projected_base = set()
    scans = lifts = split = overlap = 0
    for x in range(base.X_LIMIT):
        scans += 1
        v = base.fourth_root(base.rhs(x))
        if v is None:
            continue
        lifts += 1
        anchor = (x, v)
        found = base.horizontal(anchor)
        if found is None:
            continue
        split += 1
        row, companions = found
        if projected_base.intersection(row):
            overlap += 1
            continue
        fiber = tuple(sorted((anchor,) + companions))
        assert row == base.verified_row(fiber)
        fibers.append((fiber, row))
        projected_base.update(row)
        if len(fibers) == FIBER_LIMIT:
            break
    assert len(fibers) <= FIBER_LIMIT
    return fibers, projected_base, {
        "fiber_x_scans": scans,
        "fiber_horizontal_attempts": lifts,
        "fiber_split_sections": split,
        "fiber_nonsplit_or_degenerate": lifts - split,
        "fiber_overlap_rejections": overlap,
        "selected_horizontal_fibers": len(fibers),
    }


def secant_rows(fibers, projected_base):
    points = []
    fiber_ids = []
    for fiber_id, (fiber, _) in enumerate(fibers):
        for x, v in fiber:
            points.extend(((x, v), (x, -v % base.P)))
            fiber_ids.extend((fiber_id, fiber_id))
    seen_lines = set()
    seen_rows = set()
    unique_rows = []
    residual_frequency = Counter()
    trials = split = nonsplit = duplicate = repeated = direct = one_residual = 0
    for gap in range(1, len(points)):
        if trials == base.PAIR_LIMIT:
            break
        for index in range(len(points) - gap):
            if trials == base.PAIR_LIMIT:
                break
            if fiber_ids[index] == fiber_ids[index + gap]:
                continue
            first, second = points[index], points[index + gap]
            if first[0] == second[0]:
                continue
            trials += 1
            m = (second[1] - first[1]) * pow(second[0] - first[0], -1, base.P) % base.P
            if m == 0:
                repeated += 1
                continue
            t = (first[1] - m * first[0]) % base.P
            if (m, t) in seen_lines:
                continue
            seen_lines.add((m, t))
            c0, c1, c2 = base.divide_root(
                base.divide_root(base.quartic_line(m, t), first[0]), second[0]
            )
            disc = (c1 * c1 - 4 * c2 * c0) % base.P
            root = base.root(disc)
            if root is None:
                nonsplit += 1
                continue
            if disc == 0:
                repeated += 1
                continue
            inv = pow(2 * c2 % base.P, -1, base.P)
            x3 = (-c1 + root) * inv % base.P
            x4 = (-c1 - root) * inv % base.P
            if len({first[0], second[0], x3, x4}) != 4:
                repeated += 1
                continue
            third = (x3, (m * x3 + t) % base.P)
            fourth = (x4, (m * x4 + t) % base.P)
            row = base.verified_row((first, second, third, fourth))
            split += 1
            if row in seen_rows:
                duplicate += 1
                continue
            seen_rows.add(row)
            unique_rows.append(base.row_map(row))
            outside = [point for point in row if point not in projected_base]
            if not outside:
                direct += 1
            if len(outside) == 1:
                one_residual += 1
            residual_frequency.update(outside)
    assert trials == base.PAIR_LIMIT
    return unique_rows, residual_frequency, {
        "pair_trials": trials,
        "unique_candidate_lines": len(seen_lines),
        "split_sections": split,
        "nonsplit_sections": nonsplit,
        "duplicate_projected_rows": duplicate,
        "repeated_or_degenerate_sections": repeated,
        "unique_secant_rows": len(unique_rows),
        "direct_closed_secants": direct,
        "one_residual_secants": one_residual,
    }


def main():
    started = time.perf_counter()
    fibers, factor_base, fiber_stats = select_fibers()
    horizontal_rows = [base.row_map(row) for _, row in fibers]
    horizontal_rank = base.sparse_rank(horizontal_rows)
    assert horizontal_rank == len(fibers)
    secants, residual_frequency, secant_stats = secant_rows(fibers, factor_base)
    combined = horizontal_rows + secants
    residual_rank, closed, zero = base.recombine(combined, factor_base)
    closed_rank = base.sparse_rank(closed)
    assert closed_rank >= horizontal_rank
    result = {
        "curve": "prime192v1",
        "x_limit": base.X_LIMIT,
        "pair_limit": base.PAIR_LIMIT,
        "fiber_limit": FIBER_LIMIT,
        **fiber_stats,
        "factor_base_columns": len(factor_base),
        "horizontal_rows": len(horizontal_rows),
        "horizontal_closed_rank": horizontal_rank,
        **secant_stats,
        "off_base_residual_columns": len(residual_frequency),
        "private_off_base_residual_columns": sum(
            count == 1 for count in residual_frequency.values()
        ),
        "combined_rows": len(combined),
        "residual_matrix_rank": residual_rank,
        "residual_kernel_dimension": len(combined) - residual_rank,
        "zero_recombinations": zero,
        "nonzero_closed_rows": len(closed),
        "nonzero_closed_rank": closed_rank,
        "secant_added_closed_rank": closed_rank - horizontal_rank,
        "necessary_rank_gate": closed_rank + 1 >= len(factor_base),
        "closed_rows_sha256": base.digest_rows(closed),
    }
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))
    print(json.dumps({"elapsed_seconds": round(time.perf_counter() - started, 3),
                      "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss},
                     sort_keys=True), file=sys.stderr)


if __name__ == "__main__":
    main()
