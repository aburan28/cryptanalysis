#!/usr/bin/env python3
"""Independent integer-lift and affine-group replay of raw receipts."""
import argparse
import hashlib
import itertools
import json
import math
import random
from collections import defaultdict

DEV = ((1231, -16, 1, 1259), (2477, -7, 10, 2473),
       (4951, -1, 25, 4937))
FINAL = ((10009, 22, 44, 9931), (20011, 33, 46, 20117))


def add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y + v) % p == 0:
        return None
    slope = ((3*x*x+a) * pow(2*y, -1, p) if x == u
             else (v-y) * pow(u-x, -1, p)) % p
    z = (slope*slope-x-u) % p
    return z, (slope*(x-z)-y) % p


def mul(P, k, p, a):
    out = None
    while k:
        if k & 1:
            out = add(out, P, p, a)
        P = add(P, P, p, a)
        k >>= 1
    return out


def cbrt(p):
    h = 0
    while (h+1)**3 <= p:
        h += 1
    return h


def base_and_support(p, a, b, r):
    h, k = cbrt(p), math.isqrt(p)
    n = math.ceil(2.1*r**(1/6))
    base = []
    for x in range(-2*h, 2*h+1):
        z = x*x*x+a*x+b
        if z < 0:
            continue
        y = math.isqrt(z)
        if y*y == z and y <= 2*k:
            base.append((x % p, y % p))
            if len(base) == n:
                break
    support = defaultdict(list)
    for I in itertools.combinations(range(len(base)), 6):
        Q = None
        for j in I:
            Q = add(Q, base[j], p, a)
        support[Q].append(I)
    return base, support


def flag(p, a, b, Q):
    h, k = cbrt(p), math.isqrt(p)
    x, y = (v if v <= p//2 else v-p for v in Q)
    return abs(x) <= 4*h and abs(y) <= 4*k and y*y == x*x*x+a*x+b


def seed(label):
    return int.from_bytes(hashlib.sha256(
        f'prime-integral-lift-v1|20261224|{label}'.encode()).digest(), 'big')


def replay_targets(p, a, b, base):
    roots = defaultdict(list)
    for y in range(p):
        roots[y*y % p].append(y)
    forbidden = set(base) | {(x, (-y) % p) for x, y in base}
    rng = random.Random(seed(f'target:{p}'))
    targets = []
    while len(targets) < 32:
        x = rng.randrange(p)
        ys = roots[(x*x*x+a*x+b) % p]
        if not ys:
            continue
        y = min(ys)
        if rng.getrandbits(1):
            y = (-y) % p
        Q = x, y
        if Q not in forbidden and Q not in targets:
            targets.append(Q)
    return targets


def verify(args):
    dev = [json.loads(s) for s in open(args.dev_rows)]
    fin = [json.loads(s) for s in open(args.final_rows)]
    frozen = [json.loads(s) for s in open(args.freeze)]
    result = {'development_rows': 0, 'final_rows': 0,
              'verified_logs': 0, 'verified_witnesses': 0}
    for p, a, b, r in DEV:
        base, support = base_and_support(p, a, b, r)
        rows = [row for row in dev if row['p'] == p]
        assert len(rows) == r-1-2*len(base)
        assert len({tuple(row['Q']) for row in rows}) == len(rows)
        for row in rows:
            Q = tuple(row['Q'])
            assert (Q[1]**2-Q[0]**3-a*Q[0]-b) % p == 0
            assert row['flag'] == flag(p, a, b, Q)
            assert row['truth'] == (Q in support)
            result['development_rows'] += 1
    for p, a, b, r in FINAL:
        base, support = base_and_support(p, a, b, r)
        rows = [row for row in fin if row['p'] == p]
        freeze = next(row['frozen'] for row in frozen if row['p'] == p)
        targets = replay_targets(p, a, b, base)
        assert len(rows) == len(freeze) == len(targets) == 32
        for i, row in enumerate(rows):
            Q = tuple(row['Q'])
            assert i == row['index'] and Q == targets[i]
            assert tuple(freeze[i]['Q']) == Q
            assert row['flag'] == freeze[i]['flag'] == flag(p, a, b, Q)
            assert row['truth'] == (Q in support)
            assert row['base_size'] == len(base)
            witness = row['witness']
            assert bool(witness) == (row['truth'] and row['flag'])
            if witness:
                assert len(witness) == len(set(witness)) == 6
                S = None
                for j in witness:
                    S = add(S, base[j], p, a)
                assert S == Q
                result['verified_witnesses'] += 1
            G = None
            for x in range(p):
                ys = [y for y in range(p) if y*y % p == (x*x*x+a*x+b) % p]
                if ys:
                    G = x, min(ys)
                    break
            assert G is not None
            for arm in ('plain_rho', 'neg_rho'):
                assert mul(G, row[arm]['log'], p, a) == Q
                result['verified_logs'] += 1
            assert row['plain_rho']['log'] == row['neg_rho']['log']
            assert row['candidate_cold_fp_ops'] == (row['setup_fp_ops'] +
                row['test_fp_ops'] + row['search_fp_ops'] + row['plain_rho']['fp_ops'])
            result['final_rows'] += 1
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--dev-rows', required=True)
    parser.add_argument('--final-rows', required=True)
    parser.add_argument('--freeze', required=True)
    print(json.dumps(verify(parser.parse_args()), sort_keys=True))
