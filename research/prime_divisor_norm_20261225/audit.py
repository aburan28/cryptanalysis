#!/usr/bin/env python3
"""Independent integer-arithmetic audit of divisor, support and rho records."""
import argparse
import itertools
import json
import math


def add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y + v) % p == 0:
        return None
    if x == u:
        s = (3 * x * x + a) * pow(2 * y, -1, p) % p
    else:
        s = (v - y) * pow(u - x, -1, p) % p
    z = (s * s - x - u) % p
    return z, (s * (x - z) - y) % p


def mul(P, n, p, a):
    R = None
    while n:
        if n & 1:
            R = add(R, P, p, a)
        P = add(P, P, p, a)
        n >>= 1
    return R


def group_sum(points, p, a):
    R = None
    for P in points:
        R = add(R, P, p, a)
    return R


def cardinality(p, a, b):
    squares = [0] * p
    for y in range(p):
        squares[y * y % p] += 1
    return 1 + sum(squares[(x**3 + a * x + b) % p] for x in range(p))


def check_point(P, p, a, b):
    if P is None:
        return
    x, y = P
    assert 0 <= x < p and 0 <= y < p
    assert (y * y - x**3 - a * x - b) % p == 0


def audit_curve(c, rho=None):
    p, a, b, r = (c[k] for k in ('p', 'a', 'b', 'r'))
    assert cardinality(p, a, b) == r and p != r
    G = tuple(c['G'])
    check_point(G, p, a, b)
    assert mul(G, r, p, a) is None
    points = [tuple(P) for P in c['points']]
    assert len(points) == c['B'] and len(set(points)) == len(points)
    for P in points:
        check_point(P, p, a, b)
    rows = [(tuple(labels), tuple(T) if T is not None else None)
            for labels, T in c['triples']]
    assert len(rows) == math.comb(len(points), 3)
    support3 = set()
    for labels, T in rows:
        assert labels == tuple(sorted(set(labels))) and len(labels) == 3
        assert group_sum((points[i] for i in labels), p, a) == T
        support3.add(T)
    coefficient = c['norm_coefficients']
    infinity = sum(T is None for _, T in rows)
    assert c['norm_cost']['affine_degree'] == len(coefficient) - 1
    assert len(coefficient) - 1 + infinity == len(rows)
    assert coefficient[-1] == 1
    # Every full-point root must vanish in the reported x-only norm.
    for T in support3:
        if T is None:
            continue
        value = 0
        for v in reversed(coefficient):
            value = (value * T[0] + v) % p
        assert value == 0
    collision = c['picard_collision']
    assert collision['same_picard_class']
    original_class = mul(group_sum(points, p, a), math.comb(len(points) - 1, 2), p, a)
    assert original_class == group_sum((T for _, T in rows), p, a)
    changed = list(points)
    changed[:2] = [tuple(P) for P in collision['replacement_points']]
    assert group_sum(changed, p, a) == group_sum(points, p, a)
    other_support = {group_sum((changed[i] for i in labels), p, a)
                     for labels in itertools.combinations(range(len(changed)), 3)}
    difference = support3 ^ other_support
    assert len(difference) == collision['symmetric_difference_size']
    assert bool(difference) == collision['different_full_support']
    if difference:
        assert tuple(collision['witness_point']) in difference
    roots = {}
    for y in range(1, p):
        roots[y * y % p] = min(y, p - y)
    forbidden = {None, G, *points}
    universe = set()
    for x in range(p // 2, p):
        y = roots.get((x**3 + a * x + b) % p)
        if y is not None:
            Q = (x, y)
            if Q not in forbidden:
                universe.add(Q)
    assert len(universe) == c['eligible']
    support6 = set()
    for labels in itertools.combinations(range(len(points)), 6):
        Q = group_sum((points[i] for i in labels), p, a)
        if Q not in forbidden:
            support6.add(Q)
    assert len(support6) == c['support_size']
    assert len(support6 & universe) == c['target_support_size']
    assert c['p_rel'] == len(support6 & universe) / len(universe)
    hits = 0
    for sample in c['samples']:
        Q = tuple(sample['Q'])
        check_point(Q, p, a, b)
        assert Q in universe
        witness = sample['witness']
        assert (witness is not None) == (Q in support6)
        if witness is not None:
            hits += 1
            assert len(witness) == 6 and list(witness) == sorted(set(witness))
            assert group_sum((points[i] for i in witness), p, a) == Q
    if rho is not None:
        assert len(rho['controls']) == 64
        for row, target in zip(rho['controls'], c['targets']):
            Q = tuple(target['Q'])
            assert tuple(row['Q']) == Q
            for arm in ('plain', 'negation_aware'):
                d = row[arm]['log']
                assert 0 <= d < r and mul(G, d, p, a) == Q
    return {'r': r, 'picard_support_difference': len(difference),
            'natural_witnesses': hits, 'rho_logs': 0 if rho is None else 64}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--dev', required=True)
    parser.add_argument('--final', required=True)
    parser.add_argument('--rho', required=True)
    args = parser.parse_args()
    dev = json.load(open(args.dev))
    final = json.load(open(args.final))
    rho = json.load(open(args.rho))
    assert [c['p'] for c in final['curves']] == [c['p'] for c in rho['curves']]
    out = [audit_curve(c) for c in dev['curves']]
    out += [audit_curve(c, rr) for c, rr in zip(final['curves'], rho['curves'])]
    print(json.dumps(out, sort_keys=True))


if __name__ == '__main__':
    main()
