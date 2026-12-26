#!/usr/bin/env python3
"""Frozen one-pin modular-norm and explicit five-sum cost screen."""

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
    nonce = 0
    while True:
        x, nonce = draw(F.p, f"prime-m6-onepin-lattice/1/Q/{r}", nonce)
        tested += 1
        Q = F.lift(a, b, x)
        if Q is not None and x > base[-1][0] and x != G[0]:
            break
        nonce += 1
    return base, Q, tested, nonce


def sources(F, a, G, Q, r):
    out = []
    B = branches()
    for i in range(16):
        nonce = 0
        while True:
            u0, nonce = draw(r - 1, f"prime-m6-onepin-lattice/1/source/{r}/{i}", nonce)
            u = u0 + 1
            T = add(F, a, Q, mul(F, a, G, u, B), B)
            if T is not None:
                out.append({"T": T, "u": u, "nonce": nonce})
                break
            nonce += 1
    return out, B


def subset_sums(F, a, base, k):
    out = []
    B = branches()
    for ids in itertools.combinations(range(len(base)), k):
        P = None
        for i in ids:
            P = add(F, a, P, base[i], B)
        out.append((P, sum(1 << i for i in ids), ids))
    return out, B


def query(F, a, T, base, table):
    B = branches()
    probes = rejects = 0
    for j, P in enumerate(base):
        residual = add(F, a, T, neg(P, F.p), B)
        probes += 1
        for S, mask, ids in table.get(residual, []):
            if mask & (1 << j):
                rejects += 1
                continue
            witness = tuple(sorted((j,) + ids))
            check = None
            for i in witness:
                check = add(F, a, check, base[i], B)
            assert check == T
            return True, witness, probes, rejects, B
    return False, None, probes, rejects, B


def census(F, a, base, Q, r):
    rows, B = subset_sums(F, a, base, 6)
    support = {P for P, _, _ in rows if P not in (None, Q)}
    assert len(support) <= r - 2
    pin_support = set()
    for P, _, ids in rows:
        if P in (None, Q):
            continue
        for j in ids:
            pin_support.add((j, P))
    return {"six_subsets": len(rows), "support": len(support),
            "pin_source_pairs": len(pin_support),
            "exact_source_p_rel_num": len(support),
            "exact_source_p_rel_den": r - 2,
            "exact_pin_p_rel_num": len(pin_support),
            "exact_pin_p_rel_den": len(base) * (r - 2),
            "branches": B}


def run_curve(spec):
    p, a, b, r, G, n = spec
    began = time.perf_counter()
    F = Field(p)
    base, Q, tested, q_nonce = inputs(F, a, b, r, G, n)
    base_counts = F.counts.copy()
    F.reset()
    five, setup_branches = subset_sums(F, a, base, 5)
    setup_counts = F.counts.copy()
    table = defaultdict(list)
    for row in five:
        table[row[0]].append(row)
    F.reset()
    src, source_branches = sources(F, a, G, Q, r)
    source_counts = F.counts.copy()
    total_query = dict.fromkeys(KEYS, 0)
    result = []
    for item in src:
        F.reset()
        hit, witness, probes, rejects, B = query(F, a, item["T"], base, table)
        for key in KEYS:
            total_query[key] += F.counts[key]
        result.append({**item, "hit": hit, "witness": witness,
                       "probes": probes, "label_rejects": rejects,
                       "query_counts": F.counts.copy(), "branches": B})
    F.reset()
    diag = census(F, a, base, Q, r)
    diagnostic_counts = F.counts.copy()
    source_hit_count = sum(row["hit"] for row in result)
    cold = fp(base_counts) + fp(setup_counts) + fp(source_counts) + fp(total_query)
    p_rel = diag["exact_source_p_rel_num"] / diag["exact_source_p_rel_den"]
    projected = None if p_rel == 0 else (
        fp(base_counts) + fp(setup_counts) +
        (fp(source_counts) + fp(total_query)) / 16 / p_rel * (n + 1))
    X = base[-1][0] + 1
    return {"p": p, "a": a, "b": b, "r": r, "G": G, "N": n,
            "base": base, "Q": Q, "q_nonce": q_nonce, "x_tests": tested,
            "X": X, "X16_over_p_num": X ** 16, "X16_over_p_den": p,
            "five_entries": len(five), "five_full_keys": len(table),
            "base_counts": base_counts, "setup_counts": setup_counts,
            "source_counts": source_counts, "query_counts": total_query,
            "setup_branches": setup_branches, "source_branches": source_branches,
            "sources": result, "hits": source_hit_count,
            "cold_fp": cold, "projected_N_rows_fp": projected,
            "diagnostic": diag, "diagnostic_counts": diagnostic_counts,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss *
            (1024 if sys.platform.startswith("linux") else 1),
            "wall_s": time.perf_counter() - began}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    out = {"schema": 1, "mechanism": "one-pin five-variable modular norm gate",
           "curves": []}
    for spec in CURVES:
        row = run_curve(spec)
        out["curves"].append(row)
        print(row["r"], row["N"], row["hits"], row["cold_fp"],
              row["diagnostic"]["exact_source_p_rel_num"], flush=True)
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
