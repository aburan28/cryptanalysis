#!/usr/bin/env python3
"""Toy-only cold screen of secant-tree relation rank closure."""
import argparse
import hashlib
import json
import random
import time
from collections import defaultdict, deque

CURVES = ((1019, 6, 19, 1061), (2027, 5, 29, 1951), (5009, 7, 31, 5011))
O = None


class Ops:
    def __init__(self, p):
        self.p = p
        self.c = defaultdict(int)
        self.tonelli = None

    def add(self, a, b):
        self.c["A"] += 1
        return (a + b) % self.p

    def sub(self, a, b):
        self.c["A"] += 1
        return (a - b) % self.p

    def mul(self, a, b):
        self.c["M"] += 1
        return a * b % self.p

    def sq(self, a):
        self.c["S"] += 1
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
        self.c["I"] += 1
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
            slope = self.mul(self.add(self.mul(3, self.sq(x)), a),
                             self.inv(self.mul(2, y)))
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
        return self.c["A"] + self.c["M"] + self.c["S"]


def rho(op, G, Q, a, r, seed):
    rng = random.Random(seed)
    jumps = []
    for _ in range(16):
        u, v = rng.randrange(r), rng.randrange(r)
        jumps.append((op.point_add(op.scalar(G, u, a), op.scalar(Q, v, a), a), u, v))

    def canonical(state):
        P, u, v = state
        if P is not O and P[1] > op.p - P[1]:
            return (P[0], op.sub(0, P[1])), -u % r, -v % r
        return state

    def step(state):
        P, u, v = state
        bucket = 0 if P is O else (P[0] + 3 * P[1]) % len(jumps)
        J, ju, jv = jumps[bucket]
        return canonical((op.point_add(P, J, a), (u + ju) % r, (v + jv) % r))

    for _ in range(30):
        u, v = rng.randrange(r), rng.randrange(r)
        start = canonical((op.point_add(op.scalar(G, u, a), op.scalar(Q, v, a), a), u, v))
        slow, fast = step(start), step(step(start))
        while slow[0] != fast[0]:
            slow, fast = step(slow), step(step(fast))
        den = (fast[2] - slow[2]) % r
        if den:
            k = (slow[1] - fast[1]) * pow(den, -1, r) % r
            if op.scalar(G, k, a) == Q:
                return k
    raise RuntimeError("rho restart cap")


def rho_plain(op, G, Q, a, r, seed):
    rng = random.Random(seed)

    def step(state):
        P, u, v = state
        bucket = 0 if P is O else P[0] % 3
        if bucket == 0:
            return op.point_add(P, G, a), (u + 1) % r, v
        if bucket == 1:
            return op.point_add(P, Q, a), u, (v + 1) % r
        return op.point_add(P, P, a), 2 * u % r, 2 * v % r

    for _ in range(30):
        u, v = rng.randrange(r), rng.randrange(r)
        start = (op.point_add(op.scalar(G, u, a), op.scalar(Q, v, a), a), u, v)
        slow, fast = step(start), step(step(start))
        while slow[0] != fast[0]:
            slow, fast = step(slow), step(step(fast))
        den = (fast[2] - slow[2]) % r
        if den:
            k = (slow[1] - fast[1]) * pow(den, -1, r) % r
            if op.scalar(G, k, a) == Q:
                return k
    raise RuntimeError("plain rho restart cap")


def rho_with_fresh_walks(fn, op, G, Q, a, r, seed):
    """Charge all failed walks and retry with independent deterministic tables."""
    for attempt in range(32):
        try:
            return fn(op, G, Q, a, r, seed + attempt)
        except RuntimeError as exc:
            if "restart cap" not in str(exc):
                raise
    raise RuntimeError("32 fresh-walk rho attempts exhausted")


SLOPES = (0, 1, -1, 2, -2, 3, -3)


def child_seed(master, label):
    data = f"prime-secant-tree-depth-v1|{master}|{label}".encode()
    return int.from_bytes(hashlib.sha256(data).digest(), "big")


def enumerate_points(p, a, b):
    roots = {}
    for y in range(p):
        roots.setdefault(y * y % p, y)
    points = []
    for x in range(p):
        y = roots.get((x * x * x + a * x + b) % p)
        if y is not None:
            points.append((x, y))
            if y:
                points.append((x, p - y))
    return points


def build_base(op, a, b, n):
    result, rejected = [], 0
    for x in range(op.p):
        rhs = op.add(op.add(op.mul(op.sq(x), x), op.mul(a, x)), b)
        y = op.sqrt(rhs)
        if y is None:
            rejected += 1
            continue
        result.append((x, min(y, op.p - y)))
        if len(result) == n:
            break
    assert len(result) == n and len(set(result)) == n
    return result, rejected


def secant_split(op, P, a, b, slope):
    """Return two residual full points, or None on a nonsquare discriminant."""
    x, y = P
    lam = slope % op.p
    lam2 = op.sq(lam)
    linear = op.sub(x, lam2)
    constant = op.sub(op.add(op.add(op.sq(x), a), op.mul(lam2, x)),
                      op.mul(2 * lam, y))
    disc = op.sub(op.sq(linear), op.mul(4, constant))
    delta = op.sqrt(disc)
    if delta is None:
        return None
    inv2 = (op.p + 1) // 2
    minus_linear = op.sub(0, linear)
    xx = [op.mul(op.add(minus_linear, delta), inv2),
          op.mul(op.sub(minus_linear, delta), inv2)]
    children = []
    for u in xx:
        v = op.add(y, op.mul(lam, op.sub(u, x)))
        rhs = op.add(op.add(op.mul(op.sq(u), u), op.mul(a, u)), b)
        assert op.sq(v) == rhs
        children.append((u, v))
    R, S = children
    assert op.point_add(op.point_add(P, R, a), S, a) is O
    return R, S, disc == 0


def span_test(rows, base, target, r, base_logs=None):
    """Exact Fr span, native row rank, and optional recovered target log."""
    vertices = set(base)
    vertices.add(target)
    for triple in rows:
        vertices.update(triple)
    index = {P: i for i, P in enumerate(sorted(vertices))}
    fr = Ops(r)
    basis = {}

    def reduce(row, rhs, insert):
        row = {k: v % r for k, v in row.items() if v % r}
        while row:
            pivot = min(row)
            if pivot not in basis:
                if not insert:
                    return False, None
                inverse = fr.inv(row[pivot])
                normalized = {j: fr.mul(v, inverse) for j, v in row.items()}
                basis[pivot] = (normalized, fr.mul(rhs, inverse))
                return True, None
            factor = row[pivot]
            b_row, b_rhs = basis[pivot]
            for j, v in b_row.items():
                new = fr.sub(row.get(j, 0), fr.mul(factor, v))
                if new:
                    row[j] = new
                else:
                    row.pop(j, None)
            rhs = fr.sub(rhs, fr.mul(factor, b_rhs))
        return False, (-rhs) % r

    for triple in rows:
        row = {}
        for P in triple:
            j = index[P]
            row[j] = (row.get(j, 0) + 1) % r
        reduce(row, 0, True)
    native_rank = len(basis)
    for P in base:
        rhs = 0 if base_logs is None else base_logs[P]
        reduce({index[P]: 1}, rhs, True)
    augmented_rank = len(basis)
    _, recovered = reduce({index[target]: 1}, 0, False)
    return dict(closed=recovered is not None, candidate_log=recovered,
                native_rank=native_rank, augmented_rank=augmented_rank,
                unresolved_dim=len(vertices) - augmented_rank,
                fr_ops=fr.price(), fr_inv=fr.c['I'], columns=len(vertices))


def tree_prefixes(p, a, b, r, base, Q, policy='first'):
    """Cold per-target prefixes; each depth reports one fresh span-test cost."""
    op = Ops(p)
    base_set = set(base)
    queue = deque([(Q, 0, None)])
    seen, expanded, rows = {Q}, set(), []
    rejected = tested = collisions = base_hits = degenerate = 0
    peak_queue = 1
    outputs = []
    for depth in range(1, 5):
        while queue and queue[0][1] < depth:
            P, level, incoming_slope = queue.popleft()
            if P in expanded or P in base_set:
                continue
            expanded.add(P)
            split = None
            rotated = SLOPES[level % len(SLOPES):] + SLOPES[:level % len(SLOPES)]
            chosen_slope = None
            best_score = -1
            for slope in rotated:
                if slope == incoming_slope:
                    continue
                tested += 1
                candidate = secant_split(op, P, a, b, slope)
                if candidate is None:
                    rejected += 1
                    continue
                score = (2 * sum(child in base_set for child in candidate[:2])
                         + sum(child in seen for child in candidate[:2]))
                if policy == 'first' or score > best_score:
                    split, chosen_slope, best_score = candidate, slope, score
                if policy == 'first':
                    break
            if split is None:
                continue
            R, S, repeated = split
            degenerate += int(repeated or R == P or S == P)
            rows.append((P, R, S))
            for child in (R, S):
                base_hits += int(child in base_set)
                if child in seen:
                    collisions += 1
                else:
                    seen.add(child)
                    if child not in base_set:
                        queue.append((child, level + 1, chosen_slope))
            peak_queue = max(peak_queue, len(queue))
        rank = span_test(rows, base, Q, r)
        outputs.append(dict(depth=depth, success_rows=len(rows),
                            generated_points=len(seen), rejected_slopes=rejected,
                            tested_slopes=tested,
                            collisions=collisions, base_hits=base_hits,
                            degenerate=degenerate, fp_ops=op.price(),
                            fp_inv=op.c['I'], peak_points=len(seen) + len(base),
                            peak_rows=len(rows), peak_queue=peak_queue, **rank))
    return outputs, rows


def run(seed, raw_path=None, policy='first'):
    assert policy in ('first', 'greedy')
    all_curves = []
    raw_stream = open(raw_path, 'w', encoding='utf-8') if raw_path else None
    for p, a, b, r in CURVES:
        start = time.monotonic()
        points = enumerate_points(p, a, b)
        assert (4 * a**3 + 27 * b**2) % p != 0
        assert len(points) + 1 == r and r != p and r != p + 1
        G = points[0]
        n = max(2, round(r ** (1 / 3)))
        setup_op = Ops(p)
        base, rejected_base = build_base(setup_op, a, b, n)
        setup_fp = setup_op.price()
        pool = [Q for Q in points if Q not in set(base)]
        heldout_Q = random.Random(child_seed(seed, f'target:{p}')).choice(pool)
        census_pool = [Q for Q in pool if Q != heldout_Q]
        stats = [dict(queries=0, hits=0, fp_sum=0, fr_sum=0,
                      rank_sum=0, unresolved_sum=0, max_points=0,
                      max_rows=0, rejected_sum=0, collisions_sum=0,
                      base_hits_sum=0, tested_sum=0) for _ in range(4)]
        sampled = 0
        for Q in census_pool:
            prefixes, _ = tree_prefixes(p, a, b, r, base, Q, policy)
            for item in prefixes:
                stat = stats[item['depth'] - 1]
                stat['queries'] += 1
                stat['hits'] += int(item['closed'])
                stat['fp_sum'] += item['fp_ops']
                stat['fr_sum'] += item['fr_ops']
                stat['rank_sum'] += item['native_rank']
                stat['unresolved_sum'] += item['unresolved_dim']
                stat['max_points'] = max(stat['max_points'], item['peak_points'])
                stat['max_rows'] = max(stat['max_rows'], item['peak_rows'])
                stat['rejected_sum'] += item['rejected_slopes']
                stat['collisions_sum'] += item['collisions']
                stat['base_hits_sum'] += item['base_hits']
                stat['tested_sum'] += item['tested_slopes']
                if raw_stream:
                    raw_stream.write(json.dumps(dict(p=p, r=r, policy=policy,
                                                     target=list(Q),
                                                     **item), separators=(',', ':')) + '\n')
            sampled += 1
            if time.monotonic() - start > 180:
                break
        censored = sampled < len(census_pool)
        summary = []
        for depth in range(1, 5):
            stat = stats[depth - 1]
            hits = stat['hits']
            mean_fp = setup_fp + stat['fp_sum'] / stat['queries']
            mean_fr = stat['fr_sum'] / stat['queries']
            prob = None if censored else hits / len(census_pool)
            summary.append(dict(depth=depth, queries=stat['queries'], hits=hits,
                                p_rel=prob, mean_cold_fp_ops=mean_fp,
                                mean_fr_ops=mean_fr,
                                projected_B_rows_fp_ops=None if not prob else
                                mean_fp * n / prob,
                                projected_B_rows_fr_ops=None if not prob else
                                mean_fr * n / prob,
                                mean_native_rank=stat['rank_sum'] / stat['queries'],
                                mean_unresolved_dim=stat['unresolved_sum'] / stat['queries'],
                                mean_rejected_slopes=stat['rejected_sum'] / stat['queries'],
                                mean_collisions=stat['collisions_sum'] / stat['queries'],
                                mean_base_hits=stat['base_hits_sum'] / stat['queries'],
                                mean_tested_slopes=stat['tested_sum'] / stat['queries'],
                                max_peak_points=stat['max_points'],
                                max_peak_rows=stat['max_rows']))
        heldout_prefixes, _ = tree_prefixes(p, a, b, r, base, heldout_Q,
                                           policy)
        rho_seed = child_seed(seed, f'rho:{p}')
        neg_op, plain_op = Ops(p), Ops(p)
        rho_log = rho_with_fresh_walks(rho, neg_op, G, heldout_Q, a, r, rho_seed)
        assert rho_with_fresh_walks(rho_plain, plain_op, G, heldout_Q, a, r,
                                    rho_seed) == rho_log
        control_fp = min(neg_op.price(), plain_op.price())
        verify_op = Ops(p)
        assert verify_op.scalar(G, rho_log, a) == heldout_Q
        for item in heldout_prefixes:
            item['final_log'] = rho_log
            item['used_rho_fallback'] = True
            item['cold_total_with_fallback_fp_ops'] = (setup_fp + item['fp_ops']
                + control_fp + verify_op.price())
        all_curves.append(dict(p=p, a=a, b=b, r=r, base_size=n,
                               rejected_base=rejected_base, setup_fp_ops=setup_fp,
                               target_population=len(census_pool),
                               eligible_population=len(pool), censored=censored,
                               heldout_target=list(heldout_Q), heldout_log=rho_log,
                               rho_neg_fp_ops=neg_op.price(),
                               rho_plain_fp_ops=plain_op.price(),
                               rho_best_fp_ops=control_fp,
                               verification_fp_ops=verify_op.price(),
                               summary=summary, heldout=heldout_prefixes))
    if raw_stream:
        raw_stream.close()
    return dict(schema='prime-secant-tree-depth/v1', seed=seed,
                slopes=list(SLOPES), policy=policy, curves=all_curves)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, default=20261224)
    ap.add_argument('--raw', help='stream every target/depth record as JSONL')
    ap.add_argument('--policy', choices=('first', 'greedy'), default='first')
    args = ap.parse_args()
    print(json.dumps(run(args.seed, args.raw, args.policy), indent=2))
