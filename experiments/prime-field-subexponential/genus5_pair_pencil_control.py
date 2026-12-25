#!/usr/bin/env python3
"""Frozen deterministic finite-field control for the genus-five pair-to-pencil map.

See genus5_pair_pencil_protocol.md. No random inputs or adaptive reruns.
"""

import hashlib
import itertools
import json
from pathlib import Path


P = 31
T = tuple(range(5))
PAIR_CAP = 300


def inv(a):
    return pow(a % P, -1, P)


def normalize(v):
    first = next((x for x in v if x % P), None)
    if first is None:
        raise ValueError("zero projective vector")
    scale = inv(first)
    return tuple((x * scale) % P for x in v)


def rank(rows):
    a = [list(row) for row in rows]
    if not a:
        return 0
    lead = 0
    for col in range(len(a[0])):
        pivot = next((i for i in range(lead, len(a)) if a[i][col] % P), None)
        if pivot is None:
            continue
        a[lead], a[pivot] = a[pivot], a[lead]
        factor = inv(a[lead][col])
        a[lead] = [(factor * x) % P for x in a[lead]]
        for i in range(len(a)):
            if i != lead:
                factor = a[i][col]
                a[i] = [(x - factor * y) % P for x, y in zip(a[i], a[lead])]
        lead += 1
        if lead == len(a):
            break
    return lead


def solve3(a, b):
    aug = [list(row) + [value] for row, value in zip(a, b)]
    for col in range(3):
        pivot = next(i for i in range(col, 3) if aug[i][col] % P)
        aug[col], aug[pivot] = aug[pivot], aug[col]
        factor = inv(aug[col][col])
        aug[col] = [(factor * x) % P for x in aug[col]]
        for i in range(3):
            if i != col:
                factor = aug[i][col]
                aug[i] = [(x - factor * y) % P for x, y in zip(aug[i], aug[col])]
    return tuple(row[3] for row in aug)


def q(k, v):
    return sum(pow(t, k, P) * x * x for t, x in zip(T, v)) % P


def points():
    roots = {a: [] for a in range(P)}
    for x in range(P):
        roots[x * x % P].append(x)
    a = [[pow(t, k, P) for t in T[2:]] for k in range(3)]
    found = set()
    for s0 in range(P):
        for s1 in range(P):
            b = [(-pow(T[0], k, P) * s0 - pow(T[1], k, P) * s1) % P
                 for k in range(3)]
            s = (s0, s1) + solve3(a, b)
            assert all(sum(pow(t, k, P) * z for t, z in zip(T, s)) % P == 0
                       for k in range(3))
            if all(roots[x] for x in s):
                for x in itertools.product(*(roots[z] for z in s)):
                    if any(x):
                        found.add(normalize(x))
    return sorted(found)


def cross(a, b):
    return normalize((a[1] * b[2] - a[2] * b[1],
                      a[2] * b[0] - a[0] * b[2],
                      a[0] * b[1] - a[1] * b[0]))


def plane_points(a, b, c):
    coeffs = itertools.chain(((1, u, v) for u in range(P) for v in range(P)),
                             ((0, 1, v) for v in range(P)), ((0, 0, 1),))
    for u, v, w in coeffs:
        x = tuple((u * a[j] + v * b[j] + w * c[j]) % P for j in range(5))
        if all(q(k, x) == 0 for k in range(3)):
            yield normalize(x)


def run():
    pts = points()
    assert all(all(q(k, x) == 0 for k in range(3)) for x in pts)
    pairs = list(itertools.islice(itertools.combinations(pts, 2), PAIR_CAP))
    counts = {"pairs": len(pairs), "eligible_singular_quadrics": 0,
              "planes_with_four_distinct_rational_points": 0,
              "planes_with_other_rational_point_counts": 0}
    first = None
    for a, b in pairs:
        line = tuple(sum(pow(t, k, P) * a[j] * b[j]
                         for j, t in enumerate(T)) % P for k in range(3))
        for i, t in enumerate(T):
            diagonal = tuple(pow(t, k, P) for k in range(3))
            if rank((line, diagonal)) != 2:
                continue
            lam = cross(line, diagonal)
            diag = tuple(sum(lam[k] * pow(u, k, P) for k in range(3)) % P
                         for u in T)
            if diag[i] != 0 or any(diag[j] == 0 for j in range(5) if j != i):
                continue
            vertex = tuple(int(j == i) for j in range(5))
            if rank((a, b, vertex)) != 3:
                continue
            # The diagonal quadric has rank four and the plane is totally isotropic.
            assert all(sum(lam[k] * q(k, x) for k in range(3)) % P == 0
                       for x in (a, b, vertex))
            assert all(sum(lam[k] * q(k, tuple((x[j] + y[j]) % P
                                               for j in range(5)))
                           for k in range(3)) % P == 0
                       for x, y in ((a, b), (a, vertex), (b, vertex)))
            counts["eligible_singular_quadrics"] += 1
            fiber = set(plane_points(a, b, vertex))
            assert a in fiber and b in fiber
            if len(fiber) == 4:
                counts["planes_with_four_distinct_rational_points"] += 1
                if first is None:
                    first = {"P": a, "Q": b, "lambda": lam, "vertex_index": i,
                             "fiber": sorted(fiber),
                             "residual_pair": sorted(fiber - {a, b})}
            else:
                counts["planes_with_other_rational_point_counts"] += 1
    source = Path(__file__)
    return {"study": "genus5-pair-pencil-control-v1.2", "field_prime": P,
            "diagonal_parameters": T, "pair_cap": PAIR_CAP,
            "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
            "curve_point_count": len(pts), "counts": counts,
            "first_four_point_fiber": first}


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True, separators=(",", ":")))
