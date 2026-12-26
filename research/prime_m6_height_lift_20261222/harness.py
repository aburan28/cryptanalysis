#!/usr/bin/env python3
"""Frozen coordinate-input height-window feasibility screen, no DLP solver."""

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
    (4099, 3368, 1303, 4073, (2, 1636), (4097, 1434)),
    (65519, 35217, 65113, 65831, (0, 23000), (65516, 53336)),
    (131071, 35095, 108302, 131009, (1, 58832), (131070, 41498)),
    (524287, 45093, 323012, 524497, (0, 415214), (524286, 479292)),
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
        return self.exp(a, self.p - 2)

    def legendre(self, a):
        self.counts["legendre"] += 1
        return self.exp(a, (self.p - 1) // 2)

    def sqrt(self, a):
        assert self.p % 4 == 3
        self.counts["sqrt"] += 1
        return self.exp(a, (self.p + 1) // 4)


def fp_ops(counts):
    # Inversion, Legendre and square-root exponentiation already enter M/S.
    return sum(counts[k] for k in ("M", "S", "A"))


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
        branches["doubling"] += 1
        slope = F.mul(F.add(F.mul(3, F.sq(x1)), a), F.inv(F.mul(2, y1)))
    else:
        branches["ordinary"] += 1
        slope = F.mul(F.sub(y2, y1), F.inv(F.sub(x2, x1)))
    x3 = F.sub(F.sub(F.sq(slope), x1), x2)
    y3 = F.sub(F.mul(slope, F.sub(x1, x3)), y1)
    return (x3, y3)


def mul_point(F, a, P, k, branches):
    out = None
    while k:
        if k & 1:
            out = add_point(F, a, out, P, branches)
        k >>= 1
        if k:
            P = add_point(F, a, P, P, branches)
    return out


def neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def signed(v, p):
    return v if v <= p // 2 else v - p


def in_window(P, p, H):
    return P is not None and max(abs(signed(P[0], p)), abs(signed(P[1], p))) <= H


def target_n(r):
    n = 0
    while n**6 < r:
        n += 1
    return n


def no_wrap_h(p):
    h = 0
    while 5040 * (h + 1)**12 < p:
        h += 1
    return h


def relaxed_h(p, n):
    # Smallest integer H with 4H^2 >= p*N.
    h = math.isqrt(p * n) // 2
    while 4 * h * h < p * n:
        h += 1
    return h


def enumerate_window(F, a, b, H):
    out = []
    tested = 0
    for sx in range(-H, H + 1):
        x = sx % F.p
        tested += 1
        rhs = F.add(F.add(F.mul(F.sq(x), x), F.mul(a, x)), b)
        if rhs == 0:
            roots = [0]
        elif F.legendre(rhs) == 1:
            y = F.sqrt(rhs)
            assert F.sq(y) == rhs
            roots = [y, (-y) % F.p]
        else:
            roots = []
        for y in roots:
            P = (x, y)
            if in_window(P, F.p, H):
                out.append(P)
    assert len(out) == len(set(out))
    return out, tested


def scalar(r, i):
    n = r - 1
    lim = (1 << 256) // n * n
    nonce = 0
    while True:
        tag = f"prime-m6-height/1/{r}/{i}/{nonce}".encode()
        word = int.from_bytes(hashlib.sha256(tag).digest(), "big")
        if word < lim:
            return word % n + 1, nonce
        nonce += 1


def sum_support(p, a, base):
    if len(base) < 6:
        return set(), 0
    F = Field(p)
    branches = {k: 0 for k in ("identity", "inverse", "doubling", "ordinary")}
    support = set()
    visits = 0
    for mask in itertools.combinations(range(len(base)), 6):
        point = None
        for j in mask:
            point = add_point(F, a, point, base[j], branches)
        support.add(point)
        visits += 1
    return support, visits


def run_row(params):
    p, a, b, r, G, Q = params
    F = Field(p)
    started = time.perf_counter()
    n = target_n(r)
    H0 = no_wrap_h(p)
    H1 = relaxed_h(p, n)
    windows = {}
    for name, H in (("nowrap", H0), ("relaxed", H1)):
        F.counts = {k: 0 for k in F.counts}
        base, x_tests = enumerate_window(F, a, b, H)
        support, visits = sum_support(p, a, base)  # Auditor truth, not candidate setup.
        windows[name] = {"H": H, "base": base, "x_tests": x_tests,
                         "setup_counts": F.counts.copy(), "setup_fp_ops": fp_ops(F.counts),
                         "support_size_auditor": len(support), "six_subset_visits_auditor": visits}
        windows[name]["_support"] = support
    F.counts = {k: 0 for k in F.counts}
    branches = {k: 0 for k in ("identity", "inverse", "doubling", "ordinary")}
    natural = []
    for i in range(256):
        u, nonce = scalar(r, i)
        T = mul_point(F, a, Q, u, branches)
        assert T is not None
        R = neg(T, p)
        row = {"i": i, "u": u, "nonce": nonce, "R": R}
        for name in windows:
            w = windows[name]
            eligible = in_window(R, p, w["H"])
            truth = T in w["_support"]
            row[name] = {"target_eligible": eligible, "true_six_sum": truth,
                         "useful": eligible and truth and len(w["base"]) >= 6}
        natural.append(row)
    trial_counts = F.counts.copy()
    for name in windows:
        w = windows[name]
        w["eligible_targets"] = sum(z[name]["target_eligible"] for z in natural)
        w["natural_true"] = sum(z[name]["true_six_sum"] for z in natural)
        w["useful"] = sum(z[name]["useful"] for z in natural)
        w["uniform_window_probability_exact"] = len(w["base"]) / (r - 1)
        w["deterministic_window_probability_bound"] = (2*w["H"]+1)**2 / (r-1)
        del w["_support"]
    return {"p": p, "a": a, "b": b, "r": r, "G": G, "Q": Q,
            "N_target": n, "windows": windows, "natural": natural,
            "trial_counts": trial_counts, "trial_fp_ops": fp_ops(trial_counts),
            "mean_trial_fp_ops": fp_ops(trial_counts)/256,
            "branches": branches, "wall_s": time.perf_counter()-started,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss *
            (1024 if sys.platform.startswith("linux") else 1)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = {"schema": "prime-m6-height-lift/1", "seed_domain": "prime-m6-height/1",
           "rows": [run_row(row) for row in CURVES]}
    args.output.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    for row in out["rows"]:
        print(row["r"], row["windows"]["nowrap"]["H"],
              len(row["windows"]["nowrap"]["base"]),
              row["windows"]["nowrap"]["useful"], row["mean_trial_fp_ops"])


if __name__ == "__main__":
    main()
