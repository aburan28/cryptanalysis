#!/usr/bin/env python3
"""Minimal Fp-counted component gate for a sampled 3+3 relation tree."""
import hashlib
import itertools
import json
import math
import resource
from pathlib import Path

HERE = Path(__file__).resolve().parent
PANEL = [(4099, 3368, 1303, 4073, 20),
         (65519, 35217, 65113, 65831, 24),
         (131071, 35095, 108302, 131009, 28),
         (524287, 45093, 323012, 524497, 30)]


class Field:
    def __init__(self, p):
        self.p = p
        self.m = self.s = self.a = self.i = self.leg = self.sqrt = self.ga = 0

    def add(self, x, y):
        self.a += 1
        return (x + y) % self.p

    def sub(self, x, y):
        self.a += 1
        return (x - y) % self.p

    def mul(self, x, y):
        self.m += 1
        return x * y % self.p

    def sqr(self, x):
        self.s += 1
        return x * x % self.p

    def power(self, x, e):
        z = 1
        while e:
            if e & 1:
                z = self.mul(z, x)
            e //= 2
            if e:
                x = self.sqr(x)
        return z

    def inv(self, x):
        assert x % self.p
        self.i += 1
        return self.power(x, self.p - 2)

    def row(self):
        return dict(m=self.m, s=self.s, a=self.a, i=self.i,
                    leg=self.leg, sqrt=self.sqrt, ga=self.ga,
                    fp=self.m + self.s + self.a)


def at_x(p, a, b, x, f):
    v = f.add(f.add(f.mul(f.sqr(x), x), f.mul(a, x)), b)
    if v == 0:
        return (x, 0)
    f.leg += 1
    if f.power(v, (p - 1) // 2) != 1:
        return None
    f.sqrt += 1
    y = f.power(v, (p + 1) // 4)
    assert f.sqr(y) == v
    if y & 1:
        y = f.sub(p, y)
    return (x, y)


def neg(point, f):
    return None if point is None else (point[0], f.sub(0, point[1]))


def add(left, right, a, f):
    f.ga += 1
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u:
        if f.add(y, v) == 0:
            return None
        slope = f.mul(f.add(f.mul(3, f.sqr(x)), a),
                      f.inv(f.mul(2, y)))
    else:
        slope = f.mul(f.sub(v, y), f.inv(f.sub(u, x)))
    X = f.sub(f.sub(f.sqr(slope), x), u)
    return (X, f.sub(f.mul(slope, f.sub(x, X)), y))


def scalar(k, point, a, f):
    out = None
    while k:
        if k & 1:
            out = add(out, point, a, f)
        k >>= 1
        if k:
            point = add(point, point, a, f)
    return out


def cube_root_floor(n):
    k = int(n ** (1 / 3))
    while (k + 1) ** 3 <= n:
        k += 1
    while k ** 3 > n:
        k -= 1
    return k


def priority(master, p, side, ids):
    data = (master + b"\0" + str(p).encode("ascii") + b"\0" +
            side.encode("ascii") + b"\0" +
            b"".join(j.to_bytes(2, "big") for j in ids))
    return hashlib.sha256(data).digest()


def selected_triples(master, p, side, n, k):
    triples = itertools.combinations(range(n), 3)
    return sorted(sorted(triples, key=lambda ids: (priority(master, p, side, ids), ids))[:k])


def triple_sum(ids, base, a, f):
    i, j, k = ids
    return add(add(base[i], base[j], a, f), base[k], a, f)


def control_branches():
    f = Field(5)
    T = (0, 0)
    assert add(None, T, 1, f) == T
    assert add(T, None, 1, f) == T
    assert add(T, T, 1, f) is None
    return f.row()


def run(p, a, b, r, n, master):
    base_scan = Field(p)
    points, rejects = [], 0
    for x in range(p // 3):
        if len(points) == n + 1:
            break
        point = at_x(p, a, b, x, base_scan)
        if point is None:
            rejects += 1
        else:
            points.append(point)
    assert len(points) == n + 1
    G, base = points[0], points[1:]
    assert len(set(base)) == n
    order_check = Field(p)
    assert scalar(r, G, a, order_check) is None
    target_scan = Field(p)
    fixed_q = None
    target_rejects = 0
    for x in range(p // 2, p):
        fixed_q = at_x(p, a, b, x, target_scan)
        if fixed_q is not None:
            break
        target_rejects += 1
    assert fixed_q is not None and fixed_q not in base
    K = cube_root_floor(r)
    assert K <= math.comb(n, 3)
    left_ids = selected_triples(master, p, "L", n, K)
    right_ids = selected_triples(master, p, "R", n, K)
    left_digest = hashlib.sha256(json.dumps(left_ids).encode()).hexdigest()
    right_digest = hashlib.sha256(json.dumps(right_ids).encode()).hexdigest()
    build = Field(p)
    left_table = {}
    for ids in left_ids:
        point = triple_sum(ids, base, a, build)
        mask = sum(1 << j for j in ids)
        left_table.setdefault(point, []).append((mask, ids))
    right = []
    for ids in right_ids:
        point = triple_sum(ids, base, a, build)
        right.append((point, neg(point, build), sum(1 << j for j in ids), ids))
    left_collisions = K - len(left_table)

    # Exact full-group eligible-source census; audit work is not attack work.
    support, witness, x_support = set(), {}, set()
    audit = Field(p)
    disjoint_pairs = 0
    zero_pairs = 0
    excluded_pairs = 0
    excluded = {None, *base}
    for left_point, entries in left_table.items():
        for right_point, _negative, right_mask, right_triple in right:
            valid = next(((left_mask, left_triple) for left_mask, left_triple in entries
                          if not left_mask & right_mask), None)
            if valid is None:
                continue
            disjoint_pairs += 1
            source = add(left_point, right_point, a, audit)
            if source is None:
                zero_pairs += 1
            if source in excluded:
                excluded_pairs += 1
                continue
            support.add(source)
            witness.setdefault(source, (valid[1], right_triple))
            x_support.add(source[0])
    # If one source has two left triples with distinct masks, the loop above
    # counts it once for coverage but does not inflate its probability.
    eligible = r - 1 - n
    D = len(support)
    p_rel = D / eligible
    assert 0 < D <= K * K and p_rel < 1
    sign_false = 2 * len(x_support) - D
    assert sign_false >= 0

    query = Field(p)
    query_hits = 0
    query_wrong_disjoint = 0
    query_x_only = 0
    left_x = {point[0] for point in left_table if point is not None}
    for _point, negative, right_mask, _ids in right:
        residual = add(fixed_q, negative, a, query)
        if residual is not None and residual[0] in left_x:
            query_x_only += 1
        entries = left_table.get(residual, [])
        if entries and not any(not mask & right_mask for mask, _ in entries):
            query_wrong_disjoint += 1
        query_hits += sum(not mask & right_mask for mask, _ in entries)
    assert (query_hits > 0) == (fixed_q in support)
    verify = Field(p)
    verified = False
    if query_hits:
        left_triple, right_triple = witness[fixed_q]
        total = None
        for j in (*left_triple, *right_triple):
            total = add(total, base[j], a, verify)
        verified = total == fixed_q and len(set((*left_triple, *right_triple))) == 6
        assert verified
    optimistic = n * (1 - p_rel) * K / p_rel
    result = dict(p=p, r=r, n=n, k=K, eligible_sources=eligible,
                  left_triples_digest=left_digest, right_triples_digest=right_digest,
                  left_distinct_full=len(left_table), left_collisions=left_collisions,
                  disjoint_compressed_pairs=disjoint_pairs,
                  zero_compressed_pairs=zero_pairs,
                  excluded_compressed_pairs=excluded_pairs, distinct_support=D,
                  distinct_x=len(x_support), sign_false_points=sign_false,
                  p_rel_num=D, p_rel_den=eligible, p_rel=p_rel,
                  optimistic_n_trials=n / p_rel,
                  optimistic_failed_scan_fp=optimistic,
                  optimistic_over_sqrt_r=optimistic / math.sqrt(r),
                  fixed_q=fixed_q, fixed_q_hit=bool(query_hits),
                  fixed_q_witnesses=query_hits, fixed_q_x_hits=query_x_only,
                  fixed_q_disjoint_rejections=query_wrong_disjoint,
                  fixed_q_verified=verified,
                  base_scan_ops=base_scan.row(), base_rejections=rejects,
                  target_scan_ops=target_scan.row(), target_rejections=target_rejects,
                  order_check_ops=order_check.row(), build_ops=build.row(),
                  fixed_query_ops=query.row(), verification_ops=verify.row(),
                  audit_ops_not_charged=audit.row(),
                  exceptional_ops=control_branches(),
                  peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    print(json.dumps(result, sort_keys=True))


def main():
    raw = (HERE / "seed_manifest.json").read_bytes()
    manifest = json.loads(raw)
    master = bytes.fromhex(manifest["master_seed_hex"])
    for panel in PANEL:
        run(*panel, master)


if __name__ == "__main__":
    main()
