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


def rho_neg(op, fr, G, Q, a_curve, r, seed):
    rng = random.Random(seed)
    jumps = []
    for _ in range(16):
        u, v = rng.randrange(r), rng.randrange(r)
        jumps.append((op.point_add(op.scalar(G,u,a_curve), op.scalar(Q,v,a_curve),a_curve),u,v))

    def canonical(state):
        P, u, v = state
        if P is not O and P[1] > op.p - P[1]:
            return (P[0],op.sub(0,P[1])),fr.sub(0,u),fr.sub(0,v)
        return state

    def step(state):
        P,u,v = state
        bucket = 0 if P is O else (P[0]+3*P[1]) % len(jumps)
        J,ju,jv = jumps[bucket]
        return canonical((op.point_add(P,J,a_curve),fr.add(u,ju),fr.add(v,jv)))

    for _ in range(30):
        u,v = rng.randrange(r),rng.randrange(r)
        start = canonical((op.point_add(op.scalar(G,u,a_curve),op.scalar(Q,v,a_curve),a_curve),u,v))
        slow,fast = step(start),step(step(start))
        for _ in range(4*r):
            if slow[0] == fast[0]:
                den = fr.sub(fast[2],slow[2])
                if den:
                    k = fr.mul(fr.sub(slow[1],fast[1]),fr.inv(den))
                    if op.scalar(G,k,a_curve) == Q:
                        return k
                break
            slow,fast = step(slow),step(step(fast))
    raise RuntimeError('neg rho restart cap')


def rho_plain(op, fr, G, Q, a_curve, r, seed):
    rng = random.Random(seed)

    def step(state):
        P,u,v = state
        bucket = 0 if P is O else P[0] % 3
        if bucket == 0:
            return op.point_add(P,G,a_curve),fr.add(u,1),v
        if bucket == 1:
            return op.point_add(P,Q,a_curve),u,fr.add(v,1)
        return op.point_add(P,P,a_curve),fr.mul(2,u),fr.mul(2,v)

    for _ in range(30):
        u,v = rng.randrange(r),rng.randrange(r)
        start = (op.point_add(op.scalar(G,u,a_curve),op.scalar(Q,v,a_curve),a_curve),u,v)
        slow,fast = step(start),step(step(start))
        for _ in range(4*r):
            if slow[0] == fast[0]:
                den = fr.sub(fast[2],slow[2])
                if den:
                    k = fr.mul(fr.sub(slow[1],fast[1]),fr.inv(den))
                    if op.scalar(G,k,a_curve) == Q:
                        return k
                break
            slow,fast = step(slow),step(step(fast))
    raise RuntimeError('plain rho restart cap')



def cold_rho(fn, p, a, b, G, Q, r, label):
    op, fr = Ops(p), Ops(r)
    root_op = Ops(p)
    y = root_op.sqrt(rhs(root_op, G[0], a, b))
    assert (G[0], min(y, p-y)) == G
    root_cost = root_op.price()
    for attempt in range(32):
        try:
            k = fn(op, fr, G, Q, a, r, child_seed(label) + attempt)
            assert op.scalar(G, k, a) == Q
            return {'log': k, 'fp_ops': root_cost + op.price(),
                    'generator_root_fp_ops': root_cost,
                    'fr_ops': fr.price(), 'counts': dict(op.c),
                    'attempts': attempt + 1}
        except RuntimeError:
            pass
    raise RuntimeError('cold rho attempt cap')


def triple_table(op, base, a):
    pair_sums = {}
    for i, j in itertools.combinations(range(len(base)), 2):
        pair_sums[(i, j)] = op.point_add(base[i], base[j], a)
    triples = []
    table = defaultdict(list)
    for I in itertools.combinations(range(len(base)), 3):
        S = op.point_add(pair_sums[I[:2]], base[I[2]], a)
        triples.append((I, S))
        table[S].append(I)
    return triples, table


def triple_match(op, base, a, Q, triples, table):
    overlap = 0
    for I, S in triples:
        complement = op.point_add(Q, neg(S, op.p), a)
        op.c['lookup'] += 1
        for J in table.get(complement, ()):
            if set(I).isdisjoint(J):
                full = None
                for j in I + J:
                    full = op.point_add(full, base[j], a)
                assert full == Q
                return I + J, overlap
            overlap += 1
    return None, overlap


def final(p, a, b, r, out, freeze):
    base, _ = setup(p, a, b, r)
    G = base[0]
    assert Ops(p).scalar(G, r, a) is None
    rng = random.Random(child_seed(f'target:{p}'))
    forbidden = set(base) | {neg(P, p) for P in base}
    targets = []
    select_op = Ops(p)
    rejected = 0
    while len(targets) < 32:
        x = rng.randrange(p)
        y = select_op.sqrt(rhs(select_op, x, a, b))
        if y is None:
            rejected += 1
            continue
        y = min(y, p-y)
        if rng.getrandbits(1):
            y = (-y) % p
        Q = (x, y)
        if Q in forbidden or Q in targets:
            rejected += 1
            continue
        targets.append(Q)
    frozen = []
    for Q in targets:
        op = Ops(p)
        sign = character(op, Q[0])
        frozen.append({'Q': Q, 'sign': sign, 'flag': sign == 1,
                       'character_fp_ops': op.price()})
    freeze.write(json.dumps({'p': p, 'frozen': frozen}, sort_keys=True) + '\n')
    freeze.flush()
    support = exact_support(p, a, base)
    for i, row in enumerate(frozen):
        Q = tuple(row['Q'])
        fresh_base, setup_cost = setup(p, a, b, r)
        assert fresh_base == base
        op = Ops(p)
        table_cost = match_cost = 0
        table_entries = table_keys = overlap = 0
        witness = None
        if row['flag']:
            triples, table = triple_table(op, fresh_base, a)
            table_cost = op.price()
            table_entries = len(triples)
            table_keys = len(table)
            witness, overlap = triple_match(op, fresh_base, a, Q, triples, table)
            match_cost = op.price() - table_cost
        truth = Q in support
        assert bool(witness) == (truth and row['flag'])
        plain = cold_rho(rho_plain, p, a, b, G, Q, r, f'plain:{p}:{i}')
        negative = cold_rho(rho_neg, p, a, b, G, Q, r, f'neg:{p}:{i}')
        assert plain['log'] == negative['log']
        out.write(json.dumps({'p': p, 'index': i, **row, 'truth': truth,
                              'witness': witness, 'table_entries': table_entries,
                              'table_keys': table_keys, 'overlaps_rejected': overlap,
                              'lookups': op.c['lookup'],
                              'setup_fp_ops': setup_cost['fp_ops'],
                              'table_fp_ops': table_cost,
                              'match_fp_ops': match_cost,
                              'candidate_cold_fp_ops': setup_cost['fp_ops'] +
                                  row['character_fp_ops'] + table_cost + match_cost +
                                  plain['fp_ops'] - plain['generator_root_fp_ops'],
                              'plain_rho': plain, 'neg_rho': negative},
                             sort_keys=True) + '\n')
    return {'p': p, 'a': a, 'b': b, 'r': r, 'target_count': len(targets),
            'target_rejections': rejected,
            'target_selection_fp_ops': select_op.price(),
            'freeze_sha256': hashlib.sha256(json.dumps(frozen, sort_keys=True).encode()).hexdigest()}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--stage', choices=('development', 'final'), required=True)
    parser.add_argument('--rows', required=True)
    parser.add_argument('--summary', required=True)
    parser.add_argument('--freeze')
    args = parser.parse_args()
    summaries = []
    with open(args.rows, 'w') as out:
        if args.stage == 'development':
            for p, a, b, r in DEV:
                summaries.append(development(p, a, b, r, out))
        else:
            assert args.freeze
            with open(args.freeze, 'w') as freeze:
                for p, a, b, r in FINAL:
                    summaries.append(final(p, a, b, r, out, freeze))
    with open(args.summary, 'w') as out:
        json.dump({'stage': args.stage, 'curves': summaries}, out,
                  indent=2, sort_keys=True)
        out.write('\n')


if __name__ == '__main__':
    main()
