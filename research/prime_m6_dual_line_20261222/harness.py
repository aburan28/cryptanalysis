#!/usr/bin/env python3
"""Frozen literal dual-line slope matcher and exact 3+3 component baseline."""

import argparse
import hashlib
import itertools
import json
import resource
import sys
import time
from collections import defaultdict
from pathlib import Path


CURVES = [
    (4099, 3368, 1303, 4073, (2, 1636), (4097, 1434), 11),
    (65519, 35217, 65113, 65831, (0, 23000), (65516, 53336), 17),
    (131071, 35095, 108302, 131009, (1, 58832), (131070, 41498), 19),
    (524287, 45093, 323012, 524497, (0, 415214), (524286, 479292), 24),
]
KEYS = ("M", "S", "A", "I", "legendre", "sqrt")


class Field:
    def __init__(self, p):
        self.p = p
        self.reset()

    def reset(self):
        self.counts = {key: 0 for key in KEYS}

    def add(self, a, b):
        self.counts["A"] += 1
        return (a+b) % self.p

    def sub(self, a, b):
        self.counts["A"] += 1
        return (a-b) % self.p

    def mul(self, a, b):
        self.counts["M"] += 1
        return a*b % self.p

    def sq(self, a):
        self.counts["S"] += 1
        return a*a % self.p

    def exp(self, a, e):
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
        self.counts["I"] += 1
        return self.exp(a, self.p-2)

    def legendre(self, a):
        self.counts["legendre"] += 1
        return self.exp(a, (self.p-1)//2)

    def sqrt(self, a):
        assert self.p % 4 == 3
        self.counts["sqrt"] += 1
        return self.exp(a, (self.p+1)//4)


def fp_ops(counts):
    # Inversion/root exponentiation is already included in M/S.
    return sum(counts[k] for k in ("M", "S", "A"))


def add_point(F, a, P, Q, branches):
    if P is None:
        branches["identity"] += 1
        return Q
    if Q is None:
        branches["identity"] += 1
        return P
    x, y = P
    u, v = Q
    if x == u:
        if F.add(y, v) == 0:
            branches["inverse"] += 1
            return None
        assert y == v
        branches["doubling"] += 1
        slope = F.mul(F.add(F.mul(3, F.sq(x)), a), F.inv(F.mul(2, y)))
    else:
        branches["ordinary"] += 1
        slope = F.mul(F.sub(v, y), F.inv(F.sub(u, x)))
    z = F.sub(F.sub(F.sq(slope), x), u)
    return z, F.sub(F.mul(slope, F.sub(x, z)), y)


def neg(F, P):
    return None if P is None else (P[0], F.sub(0, P[1]))


def mul_point(F, a, P, k, branches):
    out = None
    while k:
        if k & 1:
            out = add_point(F, a, out, P, branches)
        k >>= 1
        if k:
            P = add_point(F, a, P, P, branches)
    return out


def branches():
    return {k: 0 for k in ("identity", "inverse", "doubling", "ordinary")}


def draw(mod, tag, start=0):
    bound = (1 << 256)//mod*mod
    nonce = start
    while True:
        word = int.from_bytes(hashlib.sha256(f"{tag}/{nonce}".encode()).digest(), "big")
        if word < bound:
            return word % mod, nonce
        nonce += 1


def point_at_x(F, a, b, x):
    rhs = F.add(F.add(F.mul(F.sq(x), x), F.mul(a, x)), b)
    if rhs == 0:
        return x, 0
    if F.legendre(rhs) != 1:
        return None
    y = F.sqrt(rhs)
    assert F.sq(y) == rhs
    return x, y if y % 2 == 0 else F.p-y


def build_base(F, a, b, r, n, G, Q):
    base = []
    tested = 0
    for i in range(n):
        nonce = 0
        while True:
            x, nonce = draw(F.p, f"prime-m6-dual/1/base/{r}/{i}", nonce)
            tested += 1
            P = point_at_x(F, a, b, x)
            if P is not None and P not in base and P not in (G, Q) and \
                    P != (G[0], -G[1] % F.p) and P != (Q[0], -Q[1] % F.p) and \
                    all(P[0] != Z[0] for Z in base):
                base.append(P)
                break
            nonce += 1
    return base, tested


def source(F, a, G, Q, r, i, B):
    nonce = 0
    while True:
        word, nonce = draw(r-1, f"prime-m6-dual/1/source/{r}/{i}", nonce)
        u = word+1
        T = add_point(F, a, Q, mul_point(F, a, G, u, B), B)
        if T is not None:
            return T, u, nonce
        nonce += 1


def build_sums(F, a, base, arity, B):
    out = []
    for idx in itertools.combinations(range(len(base)), arity):
        P = None
        for j in idx:
            P = add_point(F, a, P, base[j], B)
        out.append((P, sum(1 << j for j in idx), idx))
    return out


def line_slope(F, a, P, Q, counts):
    if P is None or Q is None:
        counts["infinity"] += 1
        return ("infinity",)
    x, y = P
    u, v = Q
    if x == u:
        if F.add(y, v) == 0:
            counts["vertical"] += 1
            return ("vertical",)
        assert P == Q and y != 0
        counts["tangent"] += 1
        return F.mul(F.add(F.mul(3, F.sq(x)), a), F.inv(F.mul(2, y)))
    counts["ordinary"] += 1
    return F.mul(F.sub(v, y), F.inv(F.sub(u, x)))


def dual_query(F, a, pairs, T):
    B = branches()
    exceptional = {k: 0 for k in ("infinity", "vertical", "tangent", "ordinary", "label_reject", "false_slope", "projective")}
    slope_tests = hash_probes = 0
    by_point = defaultdict(list)
    for i, (P, mask, _) in enumerate(pairs):
        by_point[P].append(i)
    for C, cmask, ci in pairs:
        R = add_point(F, a, C, neg(F, T), B)
        if R is None:
            exceptional["projective"] += 1
            for BP, bmask, bi in pairs:
                if bmask & cmask:
                    continue
                for ai in by_point.get(neg(F, BP), []):
                    hash_probes += 1
                    AP, amask, aidx = pairs[ai]
                    if amask & (bmask | cmask):
                        exceptional["label_reject"] += 1
                        continue
                    assert add_point(F, a, add_point(F, a, AP, BP, B), C, B) == T
                    return True, (aidx, bi, ci), slope_tests, hash_probes, exceptional, B
            continue
        slope_map = defaultdict(list)
        for ai, (AP, amask, _) in enumerate(pairs):
            if amask & cmask:
                continue
            key = line_slope(F, a, R, AP, exceptional)
            slope_tests += 1
            slope_map[key].append(ai)
        for BP, bmask, bi in pairs:
            if bmask & cmask:
                continue
            key = line_slope(F, a, R, BP, exceptional)
            slope_tests += 1
            hash_probes += 1
            for ai in slope_map.get(key, []):
                AP, amask, aidx = pairs[ai]
                if amask & bmask:
                    exceptional["label_reject"] += 1
                    continue
                if add_point(F, a, add_point(F, a, AP, BP, B), C, B) == T:
                    return True, (aidx, bi, ci), slope_tests, hash_probes, exceptional, B
                exceptional["false_slope"] += 1
    return False, None, slope_tests, hash_probes, exceptional, B


def direct_query(F, a, triples, table, T):
    B = branches()
    hash_probes = label_reject = 0
    for P, pmask, pi in triples:
        residual = add_point(F, a, T, neg(F, P), B)
        hash_probes += 1
        for qi in table.get(residual, []):
            Q, qmask, qidx = triples[qi]
            if pmask & qmask:
                label_reject += 1
                continue
            assert add_point(F, a, P, Q, B) == T
            return True, (pi, qidx), hash_probes, label_reject, B
    return False, None, hash_probes, label_reject, B


def run_curve(args):
    p, a, b, r, G, Q, n = args
    started = time.perf_counter()
    F = Field(p)
    base, base_tests = build_base(F, a, b, r, n, G, Q)
    base_counts = F.counts.copy()
    F.reset()
    pairs = build_sums(F, a, base, 2, branches())
    pair_counts = F.counts.copy()
    F.reset()
    triples = build_sums(F, a, base, 3, branches())
    triple_counts = F.counts.copy()
    table = defaultdict(list)
    for j, (P, _, _) in enumerate(triples):
        table[P].append(j)
    F.reset()
    sources = [source(F, a, G, Q, r, i, branches()) for i in range(32)]
    source_counts = F.counts.copy()
    F.reset()
    natural = []
    dual_totals = {k: 0 for k in KEYS}
    direct_totals = {k: 0 for k in KEYS}
    for T, u, nonce in sources:
        F.reset()
        hit_d, witness_d, slopes, probes_d, exceptional, B_d = dual_query(F, a, pairs, T)
        for k in KEYS:
            dual_totals[k] += F.counts[k]
        F.reset()
        hit_m, witness_m, probes_m, rejected_m, B_m = direct_query(F, a, triples, table, T)
        for k in KEYS:
            direct_totals[k] += F.counts[k]
        assert hit_d == hit_m, (r, T, hit_d, hit_m)
        natural.append({"T": T, "u": u, "nonce": nonce, "dual_hit": hit_d,
                        "direct_hit": hit_m, "dual_witness": witness_d,
                        "direct_witness": witness_m, "slope_tests": slopes,
                        "dual_hash_probes": probes_d, "direct_hash_probes": probes_m,
                        "dual_exceptions": exceptional, "direct_label_reject": rejected_m,
                        "dual_branches": B_d, "direct_branches": B_m})
    hits = sum(x["dual_hit"] for x in natural)
    return {"p": p, "a": a, "b": b, "r": r, "G": G, "Q": Q, "N": n,
            "base": base, "base_x_tests": base_tests,
            "pair_entries": len(pairs), "triple_entries": len(triples),
            "base_counts": base_counts, "pair_counts": pair_counts,
            "triple_counts": triple_counts, "source_counts": source_counts,
            "dual_query_counts": dual_totals, "direct_query_counts": direct_totals,
            "dual_cold_fp_ops": fp_ops(base_counts)+fp_ops(pair_counts)+fp_ops(source_counts)+fp_ops(dual_totals),
            "direct_cold_fp_ops": fp_ops(base_counts)+fp_ops(triple_counts)+fp_ops(source_counts)+fp_ops(direct_totals),
            "mean_dual_query_fp_ops": fp_ops(dual_totals)/32,
            "mean_direct_query_fp_ops": fp_ops(direct_totals)/32,
            "natural": natural, "hits": hits,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss *
            (1024 if sys.platform.startswith("linux") else 1),
            "wall_s": time.perf_counter()-started}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    result = {"schema":"prime-m6-dual-line/1","rows":[run_curve(c) for c in CURVES]}
    args.output.write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")
    for row in result['rows']:
        print(row['r'],row['pair_entries'],row['triple_entries'],row['hits'],
              round(row['mean_dual_query_fp_ops'],2),round(row['mean_direct_query_fp_ops'],2))


if __name__ == '__main__':
    main()
