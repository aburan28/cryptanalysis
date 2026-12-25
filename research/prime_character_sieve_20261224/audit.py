#!/usr/bin/env python3
"""Independent affine replay of coordinate-character screen receipts."""
import argparse
import hashlib
import itertools
import json
import math
import random
from collections import defaultdict

DEV = ((1201, 4, 13, 1213), (2503, 4, 14, 2477), (5003, 5, 15, 4973))
FINAL = ((10009, 5, 8, 10039), (20011, 6, 19, 20249))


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


def signs_and_roots(p):
    roots = defaultdict(list)
    for y in range(p):
        roots[y*y % p].append(y)
    return roots


def base_and_support(p, a, b, r):
    roots = signs_and_roots(p)
    base = []
    for x in range(p):
        if x and pow(x, (p-1)//2, p) == 1:
            ys = roots[(x*x*x+a*x+b) % p]
            if ys:
                base.append((x, min(ys)))
                if len(base) == math.ceil(2.1*r**(1/6)):
                    break
    support = defaultdict(list)
    for I in itertools.combinations(range(len(base)), 6):
        Q = None
        for j in I:
            Q = add(Q, base[j], p, a)
        support[Q].append(I)
    return base, support, roots


def sign(p, Q):
    if Q[0] == 0:
        return 0
    return 1 if pow(Q[0], (p-1)//2, p) == 1 else -1


def seed(label):
    return int.from_bytes(hashlib.sha256(
        f'prime-character-sieve-v1|20261224|{label}'.encode()).digest(), 'big')


def replay_targets(p, a, b, base, roots):
    rng = random.Random(seed(f'target:{p}'))
    forbidden = set(base) | {(x, (-y) % p) for x, y in base}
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


def audit(args):
    dev = [json.loads(s) for s in open(args.dev_rows)]
    fin = [json.loads(s) for s in open(args.final_rows)]
    freezes = [json.loads(s) for s in open(args.freeze)]
    result = {'development_rows': 0, 'final_rows': 0,
              'verified_logs': 0, 'verified_witnesses': 0}
    for p, a, b, r in DEV:
        base, support, _ = base_and_support(p, a, b, r)
        rows = [row for row in dev if row['p'] == p]
        assert len(rows) == r-1-2*len(base)
        assert len({tuple(row['Q']) for row in rows}) == len(rows)
        for row in rows:
            Q = tuple(row['Q'])
            assert (Q[1]**2-Q[0]**3-a*Q[0]-b) % p == 0
            assert row['sign'] == sign(p, Q)
            assert row['flag'] == (sign(p, Q) == 1)
            assert row['truth'] == (Q in support)
            result['development_rows'] += 1
    for p, a, b, r in FINAL:
        base, support, roots = base_and_support(p, a, b, r)
        rows = [row for row in fin if row['p'] == p]
        assert len(rows) == 32
        targets = replay_targets(p, a, b, base, roots)
        frozen = next(row['frozen'] for row in freezes if row['p'] == p)
        assert len(frozen) == 32
        for i, row in enumerate(rows):
            Q = tuple(row['Q'])
            assert i == row['index'] and Q == targets[i]
            assert tuple(frozen[i]['Q']) == Q
            assert row['flag'] == frozen[i]['flag'] == (sign(p, Q) == 1)
            assert row['truth'] == (Q in support)
            witness = row['witness']
            assert bool(witness) == (row['truth'] and row['flag'])
            if witness:
                assert len(witness) == len(set(witness)) == 6
                S = None
                for j in witness:
                    S = add(S, base[j], p, a)
                assert S == Q
                result['verified_witnesses'] += 1
            for arm in ('plain_rho', 'neg_rho'):
                assert mul(base[0], row[arm]['log'], p, a) == Q
                result['verified_logs'] += 1
            assert row['plain_rho']['log'] == row['neg_rho']['log']
            result['final_rows'] += 1
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--dev-rows', required=True)
    parser.add_argument('--final-rows', required=True)
    parser.add_argument('--freeze', required=True)
    print(json.dumps(audit(parser.parse_args()), sort_keys=True))
