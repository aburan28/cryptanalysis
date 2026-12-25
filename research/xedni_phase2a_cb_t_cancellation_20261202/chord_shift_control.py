#!/usr/bin/env python3
"""Finite-field CB tuple whose all-ones vector fails at a chord origin."""

import json

P = 29
A = 1
B = 12
G = (2, 14)
ORDER = 23
INDICES = (*range(1, 9), 10)


def add(left, right):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u and (y + v) % P == 0:
        return None
    slope = (
        (3*x*x + A) * pow(2*y, -1, P)
        if left == right
        else (v-y) * pow(u-x, -1, P)
    ) % P
    new_x = (slope*slope-x-u) % P
    return new_x, (slope*(x-new_x)-y) % P


def incidence(point):
    x, y = point
    return [x**3, x*x*y, x*y*y, y**3, x*x, x*y, y*y, x, y, 1]


def rank_mod(rows):
    rows = [[value % P for value in row] for row in rows]
    row = 0
    for column in range(len(rows[0])):
        pivot = next((i for i in range(row, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[row], rows[pivot] = rows[pivot], rows[row]
        inverse = pow(rows[row][column], -1, P)
        rows[row] = [value * inverse % P for value in rows[row]]
        for i in range(len(rows)):
            if i != row:
                factor = rows[i][column]
                rows[i] = [(a - factor*b) % P for a, b in zip(rows[i], rows[row])]
        row += 1
        if row == len(rows):
            break
    return row


def main():
    assert (4*A**3 + 27*B**2) % P != 0
    multiples = [None]
    for _ in range(ORDER):
        multiples.append(add(multiples[-1], G))
    assert multiples[-1] is None and all(multiples[1:-1])
    selected = [multiples[i] for i in INDICES]
    assert len(set(selected)) == 9
    assert all((y*y - x*x*x - A*x - B) % P == 0 for x, y in selected)
    incidence_rank = rank_mod([incidence(point) for point in selected])
    assert incidence_rank == 8  # Two independent plane cubics through the nine points.
    origin_scalar = -(INDICES[0] + INDICES[1]) % ORDER
    origin = multiples[origin_scalar]
    assert origin not in selected
    assert add(add(selected[0], selected[1]), origin) is None
    flex_sum = sum(INDICES) % ORDER
    chord_sum = sum(index - origin_scalar for index in INDICES) % ORDER
    assert flex_sum == 0 and chord_sum == 4 and (-9*origin_scalar) % ORDER == 4
    result = {
        "status": "PASS",
        "curve": "y^2=x^3+x+12 over F_29",
        "generator": G,
        "generator_order": ORDER,
        "selected_scalars": INDICES,
        "incidence_rank_mod_29": incidence_rank,
        "cubic_kernel_dimension": 10-incidence_rank,
        "chord_origin_scalar": origin_scalar,
        "chord_origin": origin,
        "all_ones_flex_sum": flex_sum,
        "all_ones_chord_sum": chord_sum,
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
