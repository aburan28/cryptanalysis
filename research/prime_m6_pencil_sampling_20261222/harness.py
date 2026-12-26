#!/usr/bin/env python3
"""Exact four-pin Semaev section-pencil operation and incidence screen."""
import itertools
import json
import math
from pathlib import Path

PANEL = [(4099, 3368, 1303, 4073, 20),
         (65519, 35217, 65113, 65831, 24),
         (131071, 35095, 108302, 131009, 28),
         (524287, 45093, 323012, 524497, 30)]


class F:
    def __init__(self, p):
        self.p = p
        self.c = dict(M=0, S=0, A=0, I=0, leg=0, sqrt=0)

    def a(self, x, y):
        self.c['A'] += 1
        return (x + y) % self.p

    def s(self, x, y):
        self.c['A'] += 1
        return (x - y) % self.p

    def m(self, x, y):
        self.c['M'] += 1
        return x * y % self.p

    def sq(self, x):
        self.c['S'] += 1
        return x * x % self.p

    def power(self, x, n):
        z = 1
        while n:
            if n & 1:
                z = self.m(z, x)
            n >>= 1
            if n:
                x = self.sq(x)
        return z

    def inv(self, x):
        assert x % self.p
        self.c['I'] += 1
        return self.power(x, self.p - 2)

    def point(self, a, b, x):
        v = self.a(self.a(self.m(self.sq(x), x), self.m(a, x)), b)
        if v == 0:
            return x, 0
        self.c['leg'] += 1
        if self.power(v, (self.p - 1) // 2) != 1:
            return None
        self.c['sqrt'] += 1
        y = self.power(v, (self.p + 1) // 4)
        assert self.sq(y) == v
        return x, min(y, self.p - y)

    def snapshot(self):
        return dict(self.c)


def select(f, a, b, n):
    points = []
    for x in range(f.p // 3):
        pt = f.point(a, b, x)
        if pt is not None:
            points.append(pt)
            if len(points) == n + 1:
                break
    assert len(points) == n + 1
    q = next(f.point(a, b, x) for x in range(f.p // 2, f.p)
             if f.point(a, b, x) is not None)
    return points[1:], q


def row(point, f):
    x, y = point
    x2, x3 = f.sq(x), f.m(f.sq(x), x)
    return [1, x, x2, x3, y, f.m(x, y), f.m(x2, y)]


def basis(rows, f):
    mat = [line[:] for line in rows]
    pivots = []
    for col in range(7):
        k = next((j for j in range(len(pivots), 5) if mat[j][col]), None)
        if k is None:
            continue
        i = len(pivots)
        mat[i], mat[k] = mat[k], mat[i]
        z = f.inv(mat[i][col])
        mat[i] = [f.m(v, z) for v in mat[i]]
        for j in range(5):
            if j != i:
                t = mat[j][col]
                mat[j] = [f.s(u, f.m(t, v)) for u, v in zip(mat[j], mat[i])]
        pivots.append(col)
        if len(pivots) == 5:
            break
    assert len(pivots) == 5
    free = [j for j in range(7) if j not in pivots]
    out = []
    for j in free:
        v = [0] * 7
        v[j] = 1
        for i, c in enumerate(pivots):
            v[c] = f.s(0, mat[i][j])
        out.append(v)
    return out


def pmul(u, v, f):
    out = [0] * (len(u) + len(v) - 1)
    for i, x in enumerate(u):
        for j, y in enumerate(v):
            out[i + j] = f.a(out[i + j], f.m(x, y))
    return out


def div_linear(poly, root, f):
    out = [0] * (len(poly) - 1)
    out[-1] = poly[-1]
    for j in range(len(out) - 2, -1, -1):
        out[j] = f.a(poly[j + 1], f.m(root, out[j + 1]))
    rem = f.a(poly[0], f.m(root, out[0]))
    assert rem == 0
    return out


def peval(v, x, f):
    z = 0
    for c in reversed(v):
        z = f.a(f.m(z, x), c)
    return z


def roots(poly, f):
    c0, c1, c2 = poly
    if c2 == 0:
        return [] if c1 == 0 else [f.m(f.s(0, c0), f.inv(c1))]
    disc = f.s(f.sq(c1), f.m(4, f.m(c0, c2)))
    if disc == 0:
        z = 0
    else:
        f.c['leg'] += 1
        if f.power(disc, (f.p - 1) // 2) != 1:
            return []
        f.c['sqrt'] += 1
        z = f.power(disc, (f.p + 1) // 4)
        assert f.sq(z) == disc
    denominator = f.inv(f.m(2, c2))
    return sorted({f.m(f.a(f.s(0, c1), s), denominator)
                   for s in (z, f.s(0, z))})


def evaluate(v, q, pins, base, a, b, f):
    aa, bb = v[:4], v[4:]
    norm = pmul(aa, aa, f)
    fb = pmul([b, a, 0, 1], pmul(bb, bb, f), f)
    norm += [0] * (len(fb) - len(norm))
    norm = [f.s(x, y) for x, y in zip(norm, fb)]
    poly = div_linear(norm, q[0], f)
    for x, _ in pins:
        poly = div_linear(poly, x, f)
    assert len(poly) == 3
    hits = []
    for x in roots(poly, f):
        bv, av = peval(bb, x, f), peval(aa, x, f)
        if bv:
            y = f.m(f.s(0, av), f.inv(bv))
            if f.sq(y) == f.a(f.a(f.m(f.sq(x), x), f.m(a, x)), b):
                hits.append((x, y))
        elif av == 0:
            pt = f.point(a, b, x)
            if pt is not None:
                hits.extend([pt, (x, f.s(0, pt[1]))])
    return len(set(hits) & base) >= 2, len(hits), poly


def run(p, a, b, r, n):
    f = F(p)
    base, q = select(f, a, b, n)
    pins = base[:4]
    minus_q = (q[0], f.s(0, q[1]))
    vecs = basis([row(pt, f) for pt in [minus_q, *pins]], f)
    setup = f.snapshot()
    base_set = set(base) - set(pins)
    trials = []
    for t in [*range(128), None]:
        before = f.snapshot()
        v = vecs[1] if t is None else [f.a(x, f.m(t, y))
                                             for x, y in zip(*vecs)]
        hit, recovered, poly = evaluate(v, q, pins, base_set, a, b, f)
        cost = {k: f.c[k] - before[k] for k in before}
        trials.append(dict(t=t, hit=hit, recovered=recovered,
                           degree=2 if poly[2] else 1 if poly[1] else 0,
                           **cost))
    # This is an exact six-word incidence upper bound, not a fitted hit rate.
    numerator = math.comb(n - 4, 2)
    denominator = r * (p + 1)
    return dict(p=p, r=r, n=n, q=q, pins=pins, basis=vecs, setup=setup,
                word_incidence=[numerator, denominator], trials=trials,
                mean_trial_fp=sum(x['M'] + x['S'] + x['A'] for x in trials)
                / len(trials), observed_hits=sum(x['hit'] for x in trials))


if __name__ == '__main__':
    here = Path(__file__).resolve().parent
    with (here / 'results.jsonl').open('w') as out:
        for case in PANEL:
            result = run(*case)
            out.write(json.dumps(result, sort_keys=True) + '\n')
            print(result['p'], result['word_incidence'],
                  result['mean_trial_fp'], result['observed_hits'])
