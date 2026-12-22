#!/usr/bin/env python3
"""Cold component screen for rank-one Korobov relation sources; no target log."""

import argparse
import hashlib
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
        self.reset()

    def reset(self):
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


def add_point(F, a, P, Q, branches):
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


def point_at_x(F, a, b, x):
    rhs = F.add(F.add(F.mul(F.sq(x), x), F.mul(a, x)), b)
    if rhs == 0:
        return x, 0
    if F.legendre(rhs) != 1:
        return None
    y = F.sqrt(rhs)
    assert F.sq(y) == rhs
    return x, y if y % 2 == 0 else F.p - y


def fp_ops(counts):
    # Inversion exponentiation is already included in M and S.
    return sum(counts[k] for k in ("M", "S", "A"))


def build_inputs(F, a, b, n):
    found = []
    base_x_tests = 0
    for x in range(F.p):
        base_x_tests += 1
        point = point_at_x(F, a, b, x)
        if point is not None:
            found.append(point)
            if len(found) == n + 1:
                break
    assert len(found) == n + 1
    G, base = found[0], found[1:]
    target_x_tests = 0
    for x in range(F.p - 1, -1, -1):
        target_x_tests += 1
        Q = point_at_x(F, a, b, x)
        if Q is not None and Q != G and Q != (G[0], (-G[1]) % F.p) and Q not in base:
            return G, base, Q, base_x_tests, target_x_tests
    raise AssertionError("no out-of-base target")


def run_curve(params):
    p, a, b, r, n = params
    F = Field(p)
    assert (4 * a**3 + 27 * b**2) % p
    started = time.perf_counter()
    G, base, Q, base_x_tests, target_x_tests = build_inputs(F, a, b, n)
    input_counts = F.counts.copy()
    F.reset()
    branches = {k: 0 for k in ("identity", "inverse", "doubling", "ordinary")}
    support = {}
    nodes = [0] * 7

    def visit(depth, start, total, mask):
        if depth == 6:
            support.setdefault(total, mask)
            return
        for j in range(start, n - (5 - depth)):
            nodes[depth + 1] += 1
            visit(depth + 1, j + 1, add_point(F, a, total, base[j], branches), mask + (j,))

    visit(0, 0, None, ())
    table_counts = F.counts.copy()
    assert nodes[6] == math.comb(n, 6)
    assert len(support) <= r
    digest = hashlib.sha256()
    for P in sorted(support, key=lambda v: (-1, -1) if v is None else v):
        digest.update(("O" if P is None else f"{P[0]},{P[1]}").encode() + b"\n")

    F.reset()
    stride_branches = {k: 0 for k in branches}
    H = add_point(F, a, G, add_point(F, a, Q, Q, stride_branches), stride_branches)
    stride_counts = F.counts.copy()
    F.reset()
    walk_branches = {k: 0 for k in branches}
    walk_hits = []
    R = None
    if H is not None:
        for i in range(1, 1025):
            R = add_point(F, a, R, H, walk_branches)
            if R in support:
                walk_hits.append({"i": i, "a": i % r, "b": (2 * i) % r,
                                  "mask": support[R]})
    walk_counts = F.counts.copy()
    assert all((hit["b"] - 2 * hit["a"]) % r == 0 for hit in walk_hits)
    p_rel = len(support) / r
    step_fp = fp_ops(walk_counts) / 1024 if H is not None else None
    setup_fp = fp_ops(input_counts) + fp_ops(table_counts) + fp_ops(stride_counts)
    return {
        "p": p, "a": a, "b": b, "r": r, "N": n, "G": G, "Q": Q,
        "factor_base": base, "z": 2, "H": H, "trap": H is None,
        "base_x_tests": base_x_tests, "target_x_tests": target_x_tests,
        "six_subset_candidates": nodes[6], "support_size": len(support),
        "support_sha256": digest.hexdigest(), "p_rel_num": len(support),
        "p_rel_den": r, "p_rel": p_rel,
        "nodes_by_depth": nodes, "table_branches": branches,
        "stride_branches": stride_branches,
        "walk_branches": walk_branches, "walk_hits_first_1024": walk_hits,
        "input_counts": input_counts, "table_counts": table_counts,
        "stride_counts": stride_counts, "walk_counts": walk_counts,
        "setup_fp_ops": setup_fp, "step_fp_ops": step_fp,
        "optimistic_n_hit_fp_ops": None if step_fp is None else n * step_fp / p_rel,
        "optimistic_cold_n_hit_fp_ops": None if step_fp is None else setup_fp + n * step_fp / p_rel,
        "useful_log_row_probability": "zero for nontrap rank-one schedule",
        "useful_row_quotient": "infinite for nontrap rank-one schedule",
        "process_peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        * (1024 if sys.platform.startswith("linux") else 1),
        "wall_s": time.perf_counter() - started,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = [run_curve(params) for params in CURVES]
    folder = Path(__file__).parent
    payload = {
        "schema": "prime-m6-korobov/1",
        "protocol_sha256": hashlib.sha256((folder / "PROTOCOL.md").read_bytes()).hexdigest(),
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "rows": rows,
    }
    args.output.write_text(json.dumps(payload, sort_keys=True, indent=2) + "\n")
    for row in rows:
        print(row["r"], row["support_size"], row["step_fp_ops"], row["trap"])


if __name__ == "__main__":
    main()
