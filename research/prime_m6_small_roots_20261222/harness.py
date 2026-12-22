#!/usr/bin/env python3
"""Frozen exact pin-four and 4+2 versus 3+3 microbenchmark."""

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
    (4099, 3368, 1303, 4073, (2, 1636), 11),
    (65519, 35217, 65113, 65831, (0, 23000), 17),
    (131071, 35095, 108302, 131009, (1, 58832), 19),
    (524287, 45093, 323012, 524497, (0, 415214), 24),
]
KEYS = ("M", "S", "A", "I", "legendre", "sqrt")


class Field:
    def __init__(self, p):
        self.p = p
        self.reset()

    def reset(self):
        self.counts = dict.fromkeys(KEYS, 0)

    def add(self, x, y):
        self.counts["A"] += 1
        return (x + y) % self.p

    def sub(self, x, y):
        self.counts["A"] += 1
        return (x - y) % self.p

    def mul(self, x, y):
        self.counts["M"] += 1
        return x * y % self.p

    def sq(self, x):
        self.counts["S"] += 1
        return x * x % self.p

    def exp(self, x, e):
        out = 1
        while e:
            if e & 1:
                out = self.mul(out, x)
            e >>= 1
            if e:
                x = self.sq(x)
        return out

    def inv(self, x):
        assert x % self.p
        self.counts["I"] += 1
        return self.exp(x, self.p - 2)

    def lift(self, a, b, x):
        rhs = self.add(self.add(self.mul(self.sq(x), x), self.mul(a, x)), b)
        if rhs == 0:
            return x, 0
        self.counts["legendre"] += 1
        if self.exp(rhs, (self.p - 1) // 2) != 1:
            return None
        assert self.p % 4 == 3
        self.counts["sqrt"] += 1
        y = self.exp(rhs, (self.p + 1) // 4)
        assert self.sq(y) == rhs
        return x, y if y % 2 == 0 else self.p - y


def fp(c):
    return c["M"] + c["S"] + c["A"]


def branches():
    return dict.fromkeys(("identity", "inverse", "doubling", "ordinary"), 0)


def add(F, a, P, Q, B):
    if P is None or Q is None:
        B["identity"] += 1
        return Q if P is None else P
    x, y = P
    u, v = Q
    if x == u:
        if F.add(y, v) == 0:
            B["inverse"] += 1
            return None
        assert y == v and y != 0
        B["doubling"] += 1
        lam = F.mul(F.add(F.mul(3, F.sq(x)), a), F.inv(F.mul(2, y)))
    else:
        B["ordinary"] += 1
        lam = F.mul(F.sub(v, y), F.inv(F.sub(u, x)))
    z = F.sub(F.sub(F.sq(lam), x), u)
    return z, F.sub(F.mul(lam, F.sub(x, z)), y)


def neg(P, p):
    return None if P is None else (P[0], -P[1] % p)


def mul(F, a, P, k, B):
    out = None
    while k:
        if k & 1:
            out = add(F, a, out, P, B)
        k >>= 1
        if k:
            P = add(F, a, P, P, B)
    return out


def draw(mod, tag, start=0):
    limit = (1 << 256) // mod * mod
    nonce = start
    while True:
        word = int.from_bytes(hashlib.sha256(f"{tag}/{nonce}".encode()).digest(), "big")
        if word < limit:
            return word % mod, nonce
        nonce += 1


def inputs(F, a, b, r, G, n):
    base = []
    tested = 0
    for x in range(F.p):
        tested += 1
        if x == G[0]:
            continue
        P = F.lift(a, b, x)
        if P is not None:
            base.append(P)
            if len(base) == n:
                break
    assert len(base) == n
    max_x = base[-1][0]
    nonce = 0
    while True:
        x, nonce = draw(F.p, f"prime-m6-small-roots/1/Q/{r}", nonce)
        tested += 1
        Q = F.lift(a, b, x)
        if Q is not None and x > max_x and x != G[0]:
            break
        nonce += 1
    return base, Q, tested, nonce


def sources(F, a, G, Q, r):
    out = []
    B = branches()
    for i in range(16):
        nonce = 0
        while True:
            u0, nonce = draw(r - 1, f"prime-m6-small-roots/1/source/{r}/{i}", nonce)
            u = u0 + 1
            T = add(F, a, Q, mul(F, a, G, u, B), B)
            if T is not None:
                out.append({"T": T, "u": u, "nonce": nonce})
                break
            nonce += 1
    return out, B


def sums(F, a, base, k):
    out = []
    B = branches()
    for ids in itertools.combinations(range(len(base)), k):
        P = None
        for i in ids:
            P = add(F, a, P, base[i], B)
        out.append((P, sum(1 << i for i in ids), ids))
    return out, B


def table_of(rows):
    out = defaultdict(list)
    for row in rows:
        out[row[0]].append(row)
    return out


def query(F, a, T, scan, table):
    B = branches()
    probes = rejects = 0
    for P, mask, ids in scan:
        residual = add(F, a, T, neg(P, F.p), B)
        probes += 1
        for Q, qmask, qids in table.get(residual, []):
            if mask & qmask:
                rejects += 1
                continue
            assert add(F, a, P, Q, B) == T
            return True, tuple(sorted(ids + qids)), probes, rejects, B
    return False, None, probes, rejects, B


def run_curve(spec):
    p, a, b, r, G, n = spec
    started = time.perf_counter()
    F = Field(p)
    base, Q, tested, q_nonce = inputs(F, a, b, r, G, n)
    base_cost = F.counts.copy()
    F.reset()
    pair, pair_branches = sums(F, a, base, 2)
    pair_cost = F.counts.copy()
    F.reset()
    triple, triple_branches = sums(F, a, base, 3)
    triple_cost = F.counts.copy()
    F.reset()
    quad, quad_branches = sums(F, a, base, 4)
    quad_cost = F.counts.copy()
    F.reset()
    src, source_branches = sources(F, a, G, Q, r)
    source_cost = F.counts.copy()
    pair_table = table_of(pair)
    triple_table = table_of(triple)
    quad_table = table_of(quad)
    totals = {name: dict.fromkeys(KEYS, 0) for name in ("pin4", "join42", "direct33")}
    natural = []
    for item in src:
        row = dict(item)
        for name, scan, table in (("pin4", quad, pair_table),
                                  ("join42", pair, quad_table),
                                  ("direct33", triple, triple_table)):
            F.reset()
            hit, witness, probes, rejects, B = query(F, a, item["T"], scan, table)
            for key in KEYS:
                totals[name][key] += F.counts[key]
            row[name] = {"hit": hit, "witness": witness, "probes": probes,
                         "label_rejects": rejects, "branches": B}
        assert row["pin4"]["hit"] == row["join42"]["hit"] == row["direct33"]["hit"]
        natural.append(row)
    hits = sum(row["direct33"]["hit"] for row in natural)
    common = fp(base_cost) + fp(source_cost)
    return {"p": p, "a": a, "b": b, "r": r, "G": G, "Q": Q, "N": n,
            "base": base, "base_max_x": base[-1][0], "x_tests": tested,
            "q_nonce": q_nonce, "pair_entries": len(pair), "triple_entries": len(triple),
            "quad_entries": len(quad), "base_counts": base_cost,
            "pair_counts": pair_cost, "triple_counts": triple_cost,
            "quad_counts": quad_cost, "source_counts": source_cost,
            "setup_branches": {"pair": pair_branches, "triple": triple_branches,
                               "quad": quad_branches, "source": source_branches},
            "query_counts": totals,
            "cold_fp": {"pin4": common + fp(pair_cost) + fp(quad_cost) + fp(totals["pin4"]),
                        "join42": common + fp(pair_cost) + fp(quad_cost) + fp(totals["join42"]),
                        "direct33": common + fp(triple_cost) + fp(totals["direct33"])},
            "mean_query_fp": {name: fp(total) / 16 for name, total in totals.items()},
            "hits": hits, "natural": natural,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss *
            (1024 if sys.platform.startswith("linux") else 1),
            "wall_s": time.perf_counter() - started}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = {"schema": "prime-m6-small-roots/1", "rows": [run_curve(c) for c in CURVES]}
    args.output.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    for row in result["rows"]:
        print(row["r"], row["N"], row["hits"], row["cold_fp"])


if __name__ == "__main__":
    main()
