#!/usr/bin/env python3
"""Toy-only charged Cauchy-Binet six-minor selector screen."""
import argparse
import hashlib
import itertools
import json
import math
import random
import sys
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


DEV = ((1091, 1, 7, 1061), (2203, 3, 9, 2113), (4421, 1, 11, 4447))
FINAL = ((8849, 2, 13, 8713), (17669, 2, 14, 17909))


def child_seed(label):
    return int.from_bytes(hashlib.sha256(
        f'prime-m6-gram-moment-v1|20261224|{label}'.encode()).digest(), 'big')


def neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def rhs(op, x, a, b):
    return op.add(op.add(op.mul(op.sq(x), x), op.mul(a, x)), b)


def features(op, P):
    x, y = P
    x2 = op.sq(x)
    x3 = op.mul(x2, x)
    return (x, y, x2, op.mul(x, y), x3, op.mul(x2, y))


def det(op, matrix):
    m = [list(row) for row in matrix]
    n = len(m)
    out = 1
    for j in range(n):
        pivot = next((k for k in range(j, n) if m[k][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            m[j], m[pivot] = m[pivot], m[j]
            out = op.sub(0, out)
        v = m[j][j]
        out = op.mul(out, v)
        inverse = op.inv(v)
        for k in range(j + 1, n):
            factor = op.mul(m[k][j], inverse)
            if factor:
                for h in range(j + 1, n):
                    m[k][h] = op.sub(m[k][h], op.mul(factor, m[j][h]))
    return out


def columns(op, base_features, Q):
    q = features(op, Q)
    return [tuple(op.sub(v, u) for v, u in zip(f, q)) for f in base_features]


def score(op, base_features, Q):
    cols = columns(op, base_features, Q)
    gram = [[0] * 6 for _ in range(6)]
    for col in cols:
        for i in range(6):
            for j in range(i, 6):
                gram[i][j] = op.add(gram[i][j], op.mul(col[i], col[j]))
    for i in range(6):
        for j in range(i):
            gram[i][j] = gram[j][i]
    return det(op, gram)


def direct_moment(op, base_features, Q):
    cols = columns(op, base_features, Q)
    total = 0
    zeros = []
    for I in itertools.combinations(range(len(cols)), 6):
        d = det(op, [[cols[j][i] for j in I] for i in range(6)])
        total = op.add(total, op.sq(d))
        if d == 0:
            zeros.append(I)
    return total, zeros


def setup(p, a, b, r):
    assert (4 * a*a*a + 27 * b*b) % p
    assert count_points(p, a, b) == r and r != p
    op = Ops(p)
    n = math.ceil(2.1 * r ** (1/6))
    base = []
    rejected = 0
    for x in range(p):
        y = op.sqrt(rhs(op, x, a, b))
        if y is None:
            rejected += 1
            continue
        base.append((x, min(y, p-y)))
        if len(base) == n:
            break
    assert len(base) == n
    bf = [features(op, neg(P, p)) for P in base]
    return base, bf, {'n': n, 'rejected_x': rejected,
                      'fp_ops': op.price(), 'counts': dict(op.c)}


def eligible_points(p, a, b, base):
    # Coordinate-only population enumeration is independent analyst work.
    squares = defaultdict(list)
    for y in range(p):
        squares[y*y % p].append(y)
    forbidden = {neg(P, p) for P in base}
    for x in range(p):
        for y in squares[(x*x*x + a*x + b) % p]:
            Q = (x, y)
            if Q not in forbidden:
                yield Q


def exact_support(p, a, base):
    op = Ops(p)  # Analyst truth oracle; never credited to candidate.
    table = defaultdict(list)
    for I in itertools.combinations(range(len(base)), 6):
        s = None
        for j in I:
            s = op.point_add(s, base[j], a)
        table[s].append(I)
    return table


def development(p, a, b, r, out):
    base, bf, setup_cost = setup(p, a, b, r)
    support = exact_support(p, a, base)
    op = Ops(p)
    positive = useful = flagged = 0
    false_negative = false_positive = None
    scores = defaultdict(lambda: [None, None])
    audits = 0
    score_ops = 0
    eligible = 0
    for Q in eligible_points(p, a, b, base):
        before = op.price()
        m = score(op, bf, Q)
        charge = op.price() - before
        score_ops += charge
        truth = Q in support
        flag = m == 0
        eligible += 1
        positive += truth
        flagged += flag
        useful += truth and flag
        if truth and not flag and false_negative is None:
            false_negative = [*Q, m]
        if flag and not truth and false_positive is None:
            false_positive = [*Q, m]
        if scores[m][int(truth)] is None:
            scores[m][int(truth)] = Q
        out.write(json.dumps({'p': p, 'Q': Q, 'score': m, 'truth': truth,
                              'flag': flag, 'score_fp_ops': charge},
                             sort_keys=True) + '\n')
        if truth or flag or eligible <= 32:
            audit_op = Ops(p)
            direct, zeros = direct_moment(audit_op, bf, Q)
            assert direct == m and bool(zeros) == truth
            for I in zeros:
                assert I in support[Q]
            audits += 1
    collision = next(([m, scores[m][0], scores[m][1]] for m in sorted(scores)
                      if all(v is not None for v in scores[m])), None)
    return {'p': p, 'a': a, 'b': b, 'r': r, 'setup': setup_cost,
            'eligible': eligible, 'positive': positive, 'flagged': flagged,
            'useful': useful, 'p_true': positive/eligible,
            'p_useful': useful/eligible, 'mean_score_fp_ops': score_ops/eligible,
            'n_relations': len(base), 'perfect_selector_floor_fp_ops':
                setup_cost['fp_ops'] + len(base)*score_ops/positive if positive else None,
            'observed_useful_floor_fp_ops':
                setup_cost['fp_ops'] + len(base)*score_ops/useful if useful else None,
            'false_negative': false_negative, 'false_positive': false_positive,
            'score_collision': collision, 'direct_minor_audits': audits}


def cold_rho(fn, p, a, G, Q, r, label):
    op, fr = Ops(p), Ops(r)
    # A cold control independently recovers its public generator coordinate.
    root_op = Ops(p)
    b = (G[1]*G[1] - G[0]**3 - a*G[0]) % p
    for x in range(p):
        y = root_op.sqrt(rhs(root_op, x, a, b))
        if y is not None:
            assert (x, min(y, p-y)) == G
            break
    root_cost = root_op.price()
    for attempt in range(32):
        try:
            k = fn(op, fr, G, Q, a, r, child_seed(label) + attempt)
            assert op.scalar(G, k, a) == Q
            return {'log': k, 'fp_ops': op.price() + root_cost,
                    'generator_root_fp_ops': root_cost, 'fr_ops': fr.price(),
                    'counts': dict(op.c), 'attempts': attempt + 1}
        except RuntimeError:
            pass
    raise RuntimeError('cold rho attempt cap')


def final(p, a, b, r, out):
    base, bf, setup_cost = setup(p, a, b, r)
    G = base[0]
    op_check = Ops(p)
    assert op_check.scalar(G, r, a) is None
    rng = random.Random(child_seed(f'target:{p}'))
    forbidden = {neg(P, p) for P in base}
    targets = []
    select_op = Ops(p)
    rejected = 0
    while len(targets) < 32:
        x = rng.randrange(p)
        y = select_op.sqrt(rhs(select_op, x, a, b))
        if y is None:
            rejected += 1
            continue
        Q = (x, min(y, p-y))
        if Q in forbidden or Q in targets:
            rejected += 1
            continue
        targets.append(Q)
    # Freeze every candidate output before revealing any discrete logarithm.
    frozen = []
    for Q in targets:
        op = Ops(p)
        m = score(op, bf, Q)
        frozen.append((Q, m, op.price()))
    score_commit = hashlib.sha256(json.dumps(frozen).encode()).hexdigest()
    support = exact_support(p, a, base)
    for i, (Q, m, charge) in enumerate(frozen):
        truth = Q in support
        audit_op = Ops(p)
        direct, zeros = direct_moment(audit_op, bf, Q)
        assert direct == m and bool(zeros) == truth
        # The only explicit recovery available to this screen enumerates every minor.
        recovery_fp_ops = audit_op.price() if m == 0 else 0
        plain = cold_rho(rho_plain, p, a, G, Q, r, f'plain:{p}:{i}')
        negated = cold_rho(rho_neg, p, a, G, Q, r, f'neg:{p}:{i}')
        assert plain['log'] == negated['log']
        out.write(json.dumps({'p': p, 'index': i, 'Q': Q, 'score': m,
                              'truth': truth, 'flag': m == 0,
                              'score_fp_ops': charge,
                              'recovery_fp_ops': recovery_fp_ops,
                              'candidate_cold_fp_ops': setup_cost['fp_ops'] +
                                  charge + recovery_fp_ops + plain['fp_ops'] -
                                  plain['generator_root_fp_ops'],
                              'plain_rho': plain, 'neg_rho': negated},
                             sort_keys=True) + '\n')
    return {'p': p, 'a': a, 'b': b, 'r': r, 'setup': setup_cost,
            'target_selection_fp_ops': select_op.price(),
            'target_rejections': rejected, 'target_count': len(targets),
            'score_commit': score_commit}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--stage', choices=('development', 'final'), required=True)
    parser.add_argument('--rows', required=True)
    parser.add_argument('--summary', required=True)
    args = parser.parse_args()
    panel = DEV if args.stage == 'development' else FINAL
    summaries = []
    with open(args.rows, 'w') as out:
        for p, a, b, r in panel:
            summaries.append((development if args.stage == 'development' else final)
                             (p, a, b, r, out))
    with open(args.summary, 'w') as out:
        json.dump({'stage': args.stage, 'curves': summaries}, out,
                  indent=2, sort_keys=True)
        out.write('\n')


if __name__ == '__main__':
    main()
