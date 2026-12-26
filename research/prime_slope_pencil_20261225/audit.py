#!/usr/bin/env python3
"""Independent integer-arithmetic replay of curve orders, witnesses and logs."""
import argparse
import itertools
import json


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
        s = ((3 * x * x + a) * pow(2 * y, -1, p)) % p
    else:
        s = ((v - y) * pow(u - x, -1, p)) % p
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
    points = [tuple(x) for x in c['points']]
    assert len(points) == c['B'] and len(set(points)) == len(points)
    for P in points:
        check_point(P, p, a, b)
        assert P[1] != 0
    roots = {}
    for y in range(1, p):
        roots[y * y % p] = min(y, p - y)
    target_universe = set()
    for x in range(p // 2, p):
        y = roots.get((x**3 + a * x + b) % p)
        if y is not None:
            Q = (x, y)
            if Q not in {None, G, *points}:
                target_universe.add(Q)
    assert len(target_universe) == c['target_universe_size']
    secants = {}
    for i, j in itertools.combinations(range(len(points)), 2):
        x, y = points[i]
        u, v = points[j]
        secants[(i, j)] = (v - y) * pow(u - x, -1, p) % p
    hits = {}
    for name in ('selected', 'random_slope'):
        arm = c[name]
        pairs = [tuple(x) for x in arm['pairs']]
        assert len(pairs) == arm['K']
        if name == 'selected':
            assert all(secants[pair] < c['L'] for pair in pairs)
            assert len(pairs) == sum(s < c['L'] for s in secants.values())
        atoms = [add(points[i], points[j], p, a) for i, j in pairs]
        assert [tuple(x) if x is not None else None for x in arm['atoms']] == atoms
        support = set()
        for labels in itertools.combinations(range(len(pairs)), 3):
            vertices = [v for k in labels for v in pairs[k]]
            if len(set(vertices)) != 6:
                continue
            Q = None
            for v in vertices:
                Q = add(Q, points[v], p, a)
            if Q not in {None, G, *points}:
                support.add(Q)
        assert len(support) == arm['support_size']
        assert arm['target_support_size'] == len(support & target_universe)
        assert arm['p_rel'] == len(support & target_universe) / arm['eligible']
        assert arm['eligible'] == len(target_universe)
        count = 0
        for sample in arm['samples']:
            Q = tuple(sample['Q'])
            check_point(Q, p, a, b)
            witness = sample['witness']
            assert (witness is not None) == (Q in support)
            if witness is not None:
                count += 1
                assert list(witness) == sorted(set(witness))
                vertices = [v for k in witness for v in pairs[k]]
                assert len(set(vertices)) == 6
                R = None
                for v in vertices:
                    R = add(R, points[v], p, a)
                assert R == Q
        hits[name] = count
    if rho is not None:
        assert len(rho['controls']) == 64
        for row, target in zip(rho['controls'], c['targets']):
            Q = tuple(target['Q'])
            assert tuple(row['Q']) == Q
            for name in ('plain', 'negation_aware'):
                d = row[name]['log']
                assert 0 <= d < r
                assert mul(G, d, p, a) == Q
    return {'r': r, 'selected_hits': hits['selected'],
            'random_slope_hits': hits['random_slope'],
            'rho_logs': 0 if rho is None else 64}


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
