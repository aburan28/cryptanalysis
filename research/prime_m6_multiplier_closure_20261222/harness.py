#!/usr/bin/env python3
"""Frozen cold component screen for scalar-multiplier-closed six-sum bases."""

import argparse
import itertools
import hashlib
import json
import math
import resource
import sys
import time
from pathlib import Path


CURVES = [
    (4099, 3368, 1303, 4073, 6),
    (65519, 35217, 65113, 65831, 7),
    (131071, 35095, 108302, 131009, 8),
    (524287, 45093, 323012, 524497, 9),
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


def mul_point(F, a, P, k, branches):
    out = None
    while k:
        if k & 1:
            out = add_point(F, a, out, P, branches)
        k >>= 1
        if k:
            P = add_point(F, a, P, P, branches)
    return out


def seed_coeff(r, i, kind):
    tag = f"prime-m6-multiplier/1/{r}/{i}/{kind}".encode()
    return int.from_bytes(hashlib.sha256(tag).digest(), "big") % r


def sha_points(points):
    h = hashlib.sha256()
    for point in sorted(points, key=lambda v: (-1, -1) if v is None else v):
        h.update(("O" if point is None else f"{point[0]},{point[1]}").encode() + b"\n")
    return h.hexdigest()


def neg(F, P):
    return None if P is None else (P[0], F.sub(0, P[1]))


def run_arm(params, m):
    p, a, b, r, n = params
    F = Field(p)
    branches = {k: 0 for k in ("identity", "inverse", "doubling", "ordinary")}
    G, base, Q, base_x_tests, target_x_tests = build_inputs(F, a, b, n)
    input_counts = F.counts.copy()
    F.reset()
    effective = []
    by_point = {}
    for j, B in enumerate(base):
        P = None
        for k in range(1, m + 1):
            P = add_point(F, a, P, B, branches)
            if P not in by_point:
                by_point[P] = len(effective)
                effective.append((P, j, k))
    duplicate_effective_tags = n * m - len(effective)
    closure_counts = F.counts.copy()
    F.reset()
    triples = []
    table = {}
    for mask in itertools.combinations(range(len(effective)), 3):
        P = None
        for idx in mask:
            P = add_point(F, a, P, effective[idx][0], branches)
        triples.append((P, mask))
        table.setdefault(P, []).append(mask)
    table_counts = F.counts.copy()
    # Separate exhaustive support census; never used by the candidate lookup.
    AF = Field(p)
    audit_branches = {k: 0 for k in branches}
    support = set()
    canonical_rows = set()
    for mask in itertools.combinations(range(len(effective)), 6):
        P = None
        row = [0] * n
        for idx in mask:
            point, j, k = effective[idx]
            P = add_point(AF, a, P, point, audit_branches)
            row[j] = (row[j] + k) % r
        support.add(P)
        canonical_rows.add(tuple(row))
    audit_counts = AF.counts.copy()
    F.reset()
    hits = []
    all_sources = []
    lookup_count = 0
    disjoint_rejects = 0
    for i in range(64):
        ai, bi = seed_coeff(r, i, "a"), seed_coeff(r, i, "b")
        R = add_point(F, a, mul_point(F, a, G, ai, branches),
                      mul_point(F, a, Q, bi, branches), branches)
        found = None
        for X, mask_x in triples:
            lookup_count += 1
            rem = add_point(F, a, R, neg(F, X), branches)
            for mask_y in table.get(rem, ()):
                if set(mask_x).isdisjoint(mask_y):
                    mask = tuple(sorted(mask_x + mask_y))
                    row = [0] * n
                    for idx in mask:
                        _, j, k = effective[idx]
                        row[j] = (row[j] + k) % r
                    found = {"mask": mask, "row": row}
                    break
                disjoint_rejects += 1
            if found is not None:
                break
        all_sources.append({"i": i, "a": ai, "b": bi, "point": R})
        if found is not None:
            hits.append({"i": i, **found})
    trial_counts = F.counts.copy()
    setup_fp = fp_ops(input_counts) + fp_ops(closure_counts) + fp_ops(table_counts)
    trial_fp = fp_ops(trial_counts)
    p_rel = len(support) / r
    per_test = trial_fp / 64
    return {
        "p": p, "a": a, "b": b, "r": r, "N": n, "m": m,
        "G": G, "Q": Q, "base": base,
        "base_x_tests": base_x_tests, "target_x_tests": target_x_tests,
        "effective": effective, "effective_count": len(effective),
        "duplicate_effective_tags": duplicate_effective_tags,
        "triple_entries": len(triples), "triple_unique_sums": len(table),
        "six_candidates": math.comb(len(effective), 6),
        "six_support": len(support), "six_support_sha256": sha_points(support),
        "canonical_row_count": len(canonical_rows),
        "p_rel": p_rel, "observed_hits": len(hits),
        "hits": hits, "sources": all_sources,
        "lookup_count": lookup_count, "disjoint_rejects": disjoint_rejects,
        "input_counts": input_counts, "closure_counts": closure_counts,
        "table_counts": table_counts, "trial_counts": trial_counts,
        "audit_counts_not_candidate": audit_counts,
        "setup_fp_ops": setup_fp, "trial_fp_ops": trial_fp,
        "per_test_fp_ops": per_test,
        "optimistic_one_hit_trial_fp_ops": per_test / p_rel,
        "optimistic_one_hit_cold_fp_ops": setup_fp + per_test / p_rel,
        "optimistic_n_hit_cold_fp_ops": setup_fp + n * per_test / p_rel,
        "process_peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        * (1024 if sys.platform.startswith("linux") else 1),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    payload = {
        "schema": "prime-m6-multiplier/1",
        "protocol_sha256": hashlib.sha256((Path(__file__).parent / "PROTOCOL.md").read_bytes()).hexdigest(),
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "rows": [run_arm(params, m) for params in CURVES for m in (1, 2, 3)],
    }
    args.output.write_text(json.dumps(payload, sort_keys=True, indent=2) + "\n")
    for row in payload["rows"]:
        print(row["r"], row["m"], row["six_support"], row["observed_hits"], row["optimistic_one_hit_cold_fp_ops"])


if __name__ == "__main__":
    main()
