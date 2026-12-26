#!/usr/bin/env python3
"""Frozen fixed-six exact-leaf component screen; no DLP solver."""

import argparse
import hashlib
import itertools
import json
import math
import resource
import sys
import time
from pathlib import Path


CURVES = [
    (4099, 3368, 1303, 4073, 11),
    (65519, 35217, 65113, 65831, 17),
    (131071, 35095, 108302, 131009, 19),
    (524287, 45093, 323012, 524497, 24),
]


class Field:
    def __init__(self, p):
        self.p = p
        self.counts = {k: 0 for k in ("M", "S", "A", "I", "legendre", "sqrt")}

    def add(self, a, b):
        self.counts["A"] += 1
        return (a + b) % self.p

    def sub(self, a, b):
        self.counts["A"] += 1
        return (a - b) % self.p

    def mul(self, a, b):
        self.counts["M"] += 1
        return a * b % self.p

    def sq(self, a):
        self.counts["S"] += 1
        return a * a % self.p

    def exp(self, a, exponent):
        out = 1
        while exponent:
            if exponent & 1:
                out = self.mul(out, a)
            exponent >>= 1
            if exponent:
                a = self.sq(a)
        return out

    def inv(self, a):
        assert a % self.p
        self.counts["I"] += 1
        return self.exp(a, self.p - 2)

    def legendre(self, a):
        self.counts["legendre"] += 1
        return self.exp(a, (self.p - 1) // 2)

    def sqrt(self, a):
        assert self.p % 4 == 3
        self.counts["sqrt"] += 1
        return self.exp(a, (self.p + 1) // 4)


def point_add(F, a, P, Q, branches):
    if P is None:
        branches["identity"] += 1
        return Q
    if Q is None:
        branches["identity"] += 1
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if F.add(y1, y2) == 0:
            branches["inverse"] += 1
            return None
        assert y1 == y2
        branches["doubling"] += 1
        slope = F.mul(F.add(F.mul(3, F.sq(x1)), a), F.inv(F.mul(2, y1)))
    else:
        branches["ordinary"] += 1
        slope = F.mul(F.sub(y2, y1), F.inv(F.sub(x2, x1)))
    x3 = F.sub(F.sub(F.sq(slope), x1), x2)
    y3 = F.sub(F.mul(slope, F.sub(x1, x3)), y1)
    return x3, y3


def base_points(F, a, b, n):
    base = []
    tested = 0
    for x in range(F.p):
        tested += 1
        rhs = F.add(F.add(F.mul(F.sq(x), x), F.mul(a, x)), b)
        if rhs == 0:
            y = 0
        elif F.legendre(rhs) == 1:
            y0 = F.sqrt(rhs)
            assert F.sq(y0) == rhs
            y = y0 if y0 % 2 == 0 else F.p - y0
        else:
            continue
        base.append((x, y))
        if len(base) == n:
            return base, tested
    raise AssertionError("insufficient base points")


def count_ops(counts):
    # Exponentiation work is already included in M and S.
    return sum(counts[k] for k in ("M", "S", "A"))


def run_curve(params):
    p, a, b, r, n = params
    F = Field(p)
    assert (4 * a**3 + 27 * b**2) % p
    base, tested = base_points(F, a, b, n)
    base_counts = F.counts.copy()
    F.counts = {k: 0 for k in base_counts}
    branches = {k: 0 for k in ("identity", "inverse", "doubling", "ordinary")}
    support = {}
    nodes = [0] * 7
    started = time.perf_counter()

    def visit(depth, start, total, mask):
        if depth == 6:
            support.setdefault(total, mask)
            return
        for i in range(start, n - (5 - depth)):
            nodes[depth + 1] += 1
            visit(depth + 1, i + 1, point_add(F, a, total, base[i], branches), mask + (i,))

    visit(0, 0, None, ())
    wall = time.perf_counter() - started
    candidates = math.comb(n, 6)
    assert nodes[6] == candidates
    assert sum(branches.values()) == sum(nodes[1:])
    assert len(support) <= r
    for P, mask in itertools.islice(support.items(), 128):
        assert len(mask) == 6 and len(set(mask)) == 6
        assert P is None or (P[1] * P[1] - P[0] ** 3 - a * P[0] - b) % p == 0
    digest = hashlib.sha256()
    for P in sorted(support, key=lambda q: (-1, -1) if q is None else q):
        digest.update(("O" if P is None else f"{P[0]},{P[1]}").encode() + b"\n")
    enum_counts = F.counts.copy()
    rel_num = len(support)
    total_fp = count_ops(base_counts) + count_ops(enum_counts)
    return {
        "p": p, "a": a, "b": b, "r": r, "N": n,
        "base_points": base, "base_x_candidates": tested,
        "base_counts": base_counts, "enumeration_counts": enum_counts,
        "branch_counts": branches, "nodes_by_depth": nodes,
        "six_subset_candidates": candidates,
        "support_size": rel_num, "p_rel_num": rel_num, "p_rel_den": r,
        "p_rel": rel_num / r,
        "support_sha256": digest.hexdigest(),
        "base_fp_ops": count_ops(base_counts),
        "enumeration_fp_ops": count_ops(enum_counts),
        "cold_fp_ops": total_fp,
        "cold_fp_ops_per_subset": total_fp / candidates,
        "optimistic_N_useful_probes": n * r / rel_num,
        "candidate_visits_over_sqrt_r": candidates / math.sqrt(r),
        "cold_fp_ops_over_sqrt_r": total_fp / math.sqrt(r),
        "process_peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        * (1024 if sys.platform.startswith("linux") else 1),
        "enumeration_wall_s": wall,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = [run_curve(params) for params in CURVES]
    payload = {
        "schema": "prime-m6-btn-leaf/1",
        "scope": "toy component, exhaustive functional leaf, no DLP performance claim",
        "protocol_sha256": hashlib.sha256(Path(__file__).with_name("PROTOCOL.md").read_bytes()).hexdigest(),
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "rows": rows,
    }
    args.output.write_text(json.dumps(payload, sort_keys=True, indent=2) + "\n")
    for row in rows:
        print(row["p"], row["N"], row["six_subset_candidates"], row["p_rel"], row["cold_fp_ops"])


if __name__ == "__main__":
    main()
