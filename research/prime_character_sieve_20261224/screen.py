#!/usr/bin/env python3
"""Toy-only charged coordinate-character six-sum screen."""
import argparse
import hashlib
import itertools
import json
import math
import random
from collections import defaultdict
O = None
class Ops:
    def __init__(self, p):
        self.p = p
        self.c = defaultdict(int)
        self.tonelli = None

    def add(self, a, b):
        self.c['A'] += 1
        return (a + b) % self.p

    def sub(self, a, b):
        self.c['A'] += 1
        return (a - b) % self.p

    def mul(self, a, b):
        self.c['M'] += 1
        return a * b % self.p

    def sq(self, a):
        self.c['S'] += 1
        return a * a % self.p

    def power(self, a, e):
        out = 1
        while e:
            if e & 1:
                out = self.mul(out, a)
            e >>= 1
            if e:
                a = self.sq(a)
        return out

    def inv(self, a):
        assert a % self.p
        self.c['I'] += 1
        return self.power(a, self.p - 2)

    def sqrt(self, a):
        a %= self.p
        if a == 0:
            return 0
        if self.power(a, (self.p - 1) // 2) != 1:
            return None
        if self.p % 4 == 3:
            root = self.power(a, (self.p + 1) // 4)
        else:
            if self.tonelli is None:
                q, s = self.p - 1, 0
                while q % 2 == 0:
                    q //= 2
                    s += 1
                z = 2
                while self.power(z, (self.p - 1) // 2) != self.p - 1:
                    z += 1
                self.tonelli = (q, s, self.power(z, q))
            q, m, c = self.tonelli
            root = self.power(a, (q + 1) // 2)
            t = self.power(a, q)
            while t != 1:
                probe, i = t, 0
                while probe != 1:
                    probe = self.sq(probe)
                    i += 1
                b = self.power(c, 1 << (m - i - 1))
                root = self.mul(root, b)
                b2 = self.sq(b)
                t = self.mul(t, b2)
                c, m = b2, i
        assert self.sq(root) == a
        return root

    def point_add(self, P, Q, a):
        if P is O:
            return Q
        if Q is O:
            return P
        x, y = P
        u, v = Q
        if x == u:
            if self.add(y, v) == 0:
                return O
            slope = self.mul(self.add(self.mul(3, self.sq(x)), a), self.inv(self.mul(2, y)))
        else:
            slope = self.mul(self.sub(v, y), self.inv(self.sub(u, x)))
        z = self.sub(self.sub(self.sq(slope), x), u)
        return z, self.sub(self.mul(slope, self.sub(x, z)), y)

    def scalar(self, P, n, a):
        out = O
        while n:
            if n & 1:
                out = self.point_add(out, P, a)
            n >>= 1
            if n:
                P = self.point_add(P, P, a)
        return out

    def price(self):
        return self.c['A'] + self.c['M'] + self.c['S']


def count_points(p, a, b):
    squares = {y * y % p for y in range(p)}
    return 1 + sum(1 if (z := (x*x*x + a*x + b) % p) == 0 else 2 if z in squares else 0 for x in range(p))


DEV = ((1201, 4, 13, 1213), (2503, 4, 14, 2477), (5003, 5, 15, 4973))
FINAL = ((10009, 5, 8, 10039), (20011, 6, 19, 20249))


def child_seed(label):
    return int.from_bytes(hashlib.sha256(
        f'prime-character-sieve-v1|20261224|{label}'.encode()).digest(), 'big')


def neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def rhs(op, x, a, b):
    return op.add(op.add(op.mul(op.sq(x), x), op.mul(a, x)), b)


def character(op, x):
    if x % op.p == 0:
        return 0
    v = op.power(x % op.p, (op.p - 1) // 2)
    assert v in (1, op.p - 1)
    return 1 if v == 1 else -1


def setup(p, a, b, r):
    assert a and b and (4*a*a*a + 27*b*b) % p
    assert count_points(p, a, b) == r and r != p
    n = math.ceil(2.1 * r ** (1/6))
    op = Ops(p)
    base = []
    rejected_sign = rejected_root = 0
    for x in range(p):
        if character(op, x) != 1:
            rejected_sign += 1
            continue
        y = op.sqrt(rhs(op, x, a, b))
        if y is None:
            rejected_root += 1
            continue
        base.append((x, min(y, p-y)))
        if len(base) == n:
            break
    assert len(base) == n and all(character(Ops(p), P[0]) == 1 for P in base)
    return base, {'n': n, 'rejected_sign_x': rejected_sign,
                  'rejected_root_x': rejected_root,
                  'fp_ops': op.price(), 'counts': dict(op.c)}


def eligible_points(p, a, b, base):
    # Exact coordinate census is analyst work, never candidate cost credit.
    squares = defaultdict(list)
    for y in range(p):
        squares[y*y % p].append(y)
    forbidden = set(base) | {neg(P, p) for P in base}
    for x in range(p):
        for y in squares[(x*x*x + a*x + b) % p]:
            Q = (x, y)
            if Q not in forbidden:
                yield Q


def exact_support(p, a, base):
    op = Ops(p)
    table = defaultdict(list)
    for I in itertools.combinations(range(len(base)), 6):
        S = None
        for j in I:
            S = op.point_add(S, base[j], a)
        table[S].append(I)
    return table


def development(p, a, b, r, out):
    base, setup_cost = setup(p, a, b, r)
    support = exact_support(p, a, base)
    op = Ops(p)
    eligible = true = passed = useful = charge = 0
    miss = false_pass = None
    for Q in eligible_points(p, a, b, base):
        before = op.price()
        sign = character(op, Q[0])
        cost = op.price() - before
        truth = Q in support
        flag = sign == 1
        eligible += 1
        true += truth
        passed += flag
        useful += truth and flag
        charge += cost
        if truth:
            audit = Ops(p)
            for I in support[Q]:
                S = None
                for j in I:
                    S = audit.point_add(S, base[j], a)
                assert S == Q and len(set(I)) == 6
        if truth and not flag and miss is None:
            miss = {'Q': Q, 'sign': sign, 'witness': support[Q][0]}
        if flag and not truth and false_pass is None:
            false_pass = {'Q': Q, 'sign': sign}
        out.write(json.dumps({'p': p, 'Q': Q, 'sign': sign, 'flag': flag,
                              'truth': truth, 'character_fp_ops': cost},
                             sort_keys=True) + '\n')
    return {'p': p, 'a': a, 'b': b, 'r': r, 'setup': setup_cost,
            'eligible': eligible, 'true': true, 'passed': passed,
            'useful': useful, 'p_true': true/eligible,
            'p_pass': passed/eligible, 'p_useful': useful/eligible,
            'retention': useful/true if true else None,
            'mean_character_fp_ops': charge/eligible,
            'perfect_selector_floor_fp_ops':
                setup_cost['fp_ops'] + len(base)*charge/true if true else None,
            'screen_floor_fp_ops':
                setup_cost['fp_ops'] + len(base)*charge/useful if useful else None,
            'first_missed_relation': miss, 'first_false_pass': false_pass}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--stage', choices=('development',), required=True)
    parser.add_argument('--rows', required=True)
    parser.add_argument('--summary', required=True)
    args = parser.parse_args()
    summaries = []
    with open(args.rows, 'w') as out:
        for p, a, b, r in DEV:
            summaries.append(development(p, a, b, r, out))
    with open(args.summary, 'w') as out:
        json.dump({'stage': args.stage, 'curves': summaries}, out,
                  indent=2, sort_keys=True)
        out.write('\n')


if __name__ == '__main__':
    main()
