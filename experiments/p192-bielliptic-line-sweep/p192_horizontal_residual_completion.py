"""Exact P-192 pilot: close quartic secant residuals with horizontal lines.

The original 10,000-by-10,000 secant schedule is repeated independently in
Python. Every added horizontal companion is charged to an expanded base.
This is a relation-incidence diagnostic, not an elliptic DLP solver.
"""

from collections import defaultdict
from hashlib import sha256
import json
import resource
import sys
import time

P = 6277101735386680763835789423207666416083908700390324961279
A = P - 3
B = int("64210519e59c80e70fa7e9ab72243049feb8deecc146b9b1", 16)
R = 6277101735386680763835789423176059013767194773182842284081
X_LIMIT = 10_000
PAIR_LIMIT = 10_000


def rhs(x):
    return (x * x * x + A * x + B) % P


def root(value):
    value %= P
    candidate = pow(value, (P + 1) // 4, P)
    return candidate if candidate * candidate % P == value else None


def fourth_root(value):
    y = root(value)
    if y is None:
        return None
    v = root(y)
    if v is None:
        v = root(-y)
    assert v is not None and pow(v, 4, P) == value % P
    return v


def elliptic(point):
    x, v = point
    assert pow(v, 4, P) == rhs(x)
    return x, v * v % P


def ec_add(left, right):
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    if left == right:
        slope = (3 * x1 * x1 + A) * pow(2 * y1, -1, P) % P
    else:
        slope = (y2 - y1) * pow(x2 - x1, -1, P) % P
    x3 = (slope * slope - x1 - x2) % P
    return x3, (slope * (x1 - x3) - y1) % P


def verified_row(points):
    total = None
    row = []
    for point in points:
        image = elliptic(point)
        total = ec_add(total, image)
        row.append(image)
    assert total is None
    assert len(row) == len(set(row))
    return tuple(sorted(row))


def divide_root(coefficients, x):
    quotient = [0] * (len(coefficients) - 1)
    quotient[-1] = coefficients[-1]
    for index in range(len(quotient) - 2, -1, -1):
        quotient[index] = (coefficients[index + 1] + x * quotient[index + 1]) % P
    assert (coefficients[0] + x * quotient[0]) % P == 0
    return quotient


def quartic_line(m, t):
    m2, t2 = m * m % P, t * t % P
    return ((B - t2 * t2) % P, (A - 4 * m * t2 * t) % P,
            (-6 * m2 * t2) % P, (1 - 4 * m2 * m * t) % P,
            (-m2 * m2) % P)


def secant_panel(lifts):
    seen_lines = set()
    seen_rows = set()
    secants = []
    trials = split = duplicate_rows = nonsplit = repeated = 0
    for gap in range(1, len(lifts)):
        if trials >= PAIR_LIMIT:
            break
        for index in range(len(lifts) - gap):
            if trials >= PAIR_LIMIT:
                break
            left, right = lifts[index], lifts[index + gap]
            if left[0] == right[0]:
                continue
            trials += 1
            m = (right[1] - left[1]) * pow(right[0] - left[0], -1, P) % P
            if m == 0:
                repeated += 1
                continue
            t = (left[1] - m * left[0]) % P
            if (m, t) in seen_lines:
                continue
            seen_lines.add((m, t))
            quadratic = divide_root(divide_root(quartic_line(m, t), left[0]), right[0])
            c0, c1, c2 = quadratic
            discriminant = (c1 * c1 - 4 * c2 * c0) % P
            square = root(discriminant)
            if square is None:
                nonsplit += 1
                continue
            if discriminant == 0:
                repeated += 1
                continue
            inv = pow(2 * c2 % P, -1, P)
            x3 = (-c1 + square) * inv % P
            x4 = (-c1 - square) * inv % P
            if len({left[0], right[0], x3, x4}) != 4:
                repeated += 1
                continue
            third = (x3, (m * x3 + t) % P)
            fourth = (x4, (m * x4 + t) % P)
            row = verified_row((left, right, third, fourth))
            split += 1
            if row in seen_rows:
                duplicate_rows += 1
            else:
                seen_rows.add(row)
                secants.append((row, third, fourth))
    assert trials == PAIR_LIMIT
    assert (split, duplicate_rows, len(secants), nonsplit, repeated) == (4910, 1246, 3664, 5090, 0)
    return secants, {"pair_trials": trials, "split_sections": split,
                     "duplicate_projected_rows": duplicate_rows,
                     "unique_secant_rows": len(secants),
                     "nonsplit_sections": nonsplit}


def horizontal(point):
    x, v = point
    discriminant = (-3 * x * x - 4 * A) % P
    square = root(discriminant)
    if square is None or discriminant == 0:
        return None
    inverse_two = pow(2, -1, P)
    x2 = (-x + square) * inverse_two % P
    x3 = (-x - square) * inverse_two % P
    if len({x, x2, x3}) != 3:
        return None
    companions = ((x2, v), (x3, v))
    row = verified_row((point,) + companions)
    return row, companions


def add_scaled(target, source, scalar):
    for col, value in source.items():
        next_value = (target.get(col, 0) + scalar * value) % R
        if next_value:
            target[col] = next_value
        else:
            target.pop(col, None)


def row_map(row):
    out = defaultdict(int)
    for col in row:
        out[col] += 1
    return dict(out)


def sparse_rank(rows):
    basis = {}
    for source in rows:
        current = {col: value % R for col, value in source.items() if value % R}
        while current:
            pivot = min(current)
            if pivot not in basis:
                scale = pow(current[pivot], -1, R)
                basis[pivot] = {col: value * scale % R for col, value in current.items()}
                break
            add_scaled(current, basis[pivot], -current[pivot])
    return len(basis)


def recombine(rows, base):
    basis = {}
    closed = []
    zero = 0
    for index, source in enumerate(rows):
        residual = {col: value for col, value in source.items() if col not in base}
        witness = {index: 1}
        while residual:
            pivot = min(residual)
            if pivot not in basis:
                scale = pow(residual[pivot], -1, R)
                basis[pivot] = (
                    {col: value * scale % R for col, value in residual.items()},
                    {row: value * scale % R for row, value in witness.items()},
                )
                break
            other, other_witness = basis[pivot]
            scale = residual[pivot]
            add_scaled(residual, other, -scale)
            add_scaled(witness, other_witness, -scale)
        else:
            full = {}
            for row_index, multiplier in witness.items():
                add_scaled(full, rows[row_index], multiplier)
            assert set(full) <= base
            if full:
                closed.append(full)
            else:
                zero += 1
    return len(basis), closed, zero


def digest_rows(rows):
    normalized = [sorted((x, y, coefficient % R) for (x, y), coefficient in row.items())
                  for row in rows]
    return sha256(json.dumps(normalized, separators=(",", ":")).encode()).hexdigest()


def main():
    started = time.perf_counter()
    assert P % 4 == 3 and A == P - 3
    lifts = []
    for x in range(X_LIMIT):
        v = fourth_root(rhs(x))
        if v is not None:
            lifts.extend(((x, v), (x, -v % P)))
    seed_base = {elliptic(point) for point in lifts}
    assert len(seed_base) == 4946 and len(lifts) == 9892
    secants, panel = secant_panel(lifts)
    residuals = {}
    for _, third, fourth in secants:
        for point in (third, fourth):
            image = elliptic(point)
            assert image not in seed_base and image not in residuals
            residuals[image] = point
    assert len(residuals) == 7328
    horizontal_by_residual = {}
    horizontal_rows = {}
    expanded_base = set(seed_base)
    for image, point in sorted(residuals.items()):
        found = horizontal(point)
        if found is None:
            continue
        row, companions = found
        horizontal_by_residual[image] = row
        horizontal_rows[row] = row_map(row)
        expanded_base.update(elliptic(other) for other in companions)
    original_rows = [row_map(row) for row, _, _ in secants]
    combined_rows = original_rows + list(horizontal_rows.values())
    residual_rank, closed, zero = recombine(combined_rows, expanded_base)
    closed_rank = sparse_rank(closed)
    active_base = set().union(*(row.keys() for row in closed)) if closed else set()
    active_frequency = defaultdict(int)
    for row in closed:
        for col in row:
            active_frequency[col] += 1
    private_active = {col for col, frequency in active_frequency.items() if frequency == 1}
    rows_with_private = sum(any(col in private_active for col in row) for row in closed)
    assert rows_with_private == len(closed) == closed_rank
    paired = sum(elliptic(third) in horizontal_by_residual and
                 elliptic(fourth) in horizontal_by_residual
                 for _, third, fourth in secants)
    result = {
        "curve": "prime192v1", "x_limit": X_LIMIT, "pair_limit": PAIR_LIMIT,
        "quartic_x": len(seed_base), "lifted_points": len(lifts),
        **panel,
        "original_seed_columns": len(seed_base),
        "original_private_residual_columns": len(residuals),
        "original_closed_rank": 0,
        "horizontal_attempts": len(residuals),
        "horizontal_split_sections": len(horizontal_by_residual),
        "unique_horizontal_rows": len(horizontal_rows),
        "horizontal_companion_columns": len(expanded_base - seed_base),
        "companion_original_residual_overlap": len((expanded_base - seed_base) & residuals.keys()),
        "expanded_base_columns": len(expanded_base),
        "paired_completed_secants": paired,
        "combined_rows": len(combined_rows),
        "residual_matrix_rank": residual_rank,
        "residual_kernel_dimension": len(combined_rows) - residual_rank,
        "recombined_closed_rows": len(closed),
        "recombined_closed_rank": closed_rank,
        "zero_recombinations": zero,
        "expanded_rank_gate": closed_rank + 1 >= len(expanded_base),
        "active_base_columns": len(active_base),
        "active_seed_columns": len(active_base & seed_base),
        "active_new_columns": len(active_base - seed_base),
        "private_active_columns": len(private_active),
        "closed_rows_with_private_active_column": rows_with_private,
        "active_rank_gate": closed_rank + 1 >= len(active_base),
        "closed_rows_sha256": digest_rows(closed),
    }
    assert len(combined_rows) - residual_rank == len(closed) + zero
    print(json.dumps(result, sort_keys=True))
    print(json.dumps({"elapsed_seconds": round(time.perf_counter() - started, 3),
                      "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss},
                     sort_keys=True), file=sys.stderr)


if __name__ == "__main__":
    main()
