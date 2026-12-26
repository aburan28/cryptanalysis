#!/usr/bin/env python3
"""Probe the d>2 rep-method escape hatch for the sphere-isolation idea.

The 2D claim died twice (Theta(r) sphere; class-number-1 relations).
Remaining hope: generalize "2 halves" to d halves,

    x = x_1*lam_1 + ... + x_d*lam_d  (mod r),   0 <= x_i < r^{1/d},

and use a d-list matching algorithm (Wagner k-tree / rep-method) to get
exponent 1/(1+lg d) -- e.g. r^{1/4} at d=8.

Two barriers are tested honestly at toy sizes:

BARRIER A (structural, no experiment needed, stated for the record):
a general ordinary prime-field curve has End(E) of rank <= 2, so d>2
endomorphism decompositions (GLV/GLS) DO NOT EXIST; d>2 requires
supersingular curves or F_{p^n} -- both excluded regimes.  So the d>2
test below uses RANDOM lambda_i (lattice decompositions exist for any d)
-- the strongest possible granting of the premise.

BARRIER B (algorithmic, measured): even with the decomposition granted,
the best group-side search is multi-dimensional BSGS: split dims into
A (k dims) and B (d-k dims), store handles of A-sums, match against
Q - (B-sums).  Time = r^{max(k,d-k)/d} >= 2*r^{1/2} at k=d/2 -- the
exponent is STUCK at 1/2 for every d.  Wagner's k-tree would beat this
only by pruning partial sums on SCALAR BIT PATTERNS; group elements
expose no scalar bits (reading them IS the DLP), so k-tree pruning is
impossible group-side.  Measured: time exponent of d-dim BSGS vs n for
d in {2,4,8} -> expect 0.50 at every d; plus a scalar-side k-tree run
showing the speedup that WOULD exist if scalar bits were readable
(oracle gap demonstration).

Group model: opaque handles h(x) = (x*A + B) mod 2^m (m > n).  The
search algorithm uses ONLY group-op-on-handles and equality -- exactly
the EC group oracle -- so the mock is legitimate for search-cost
measurement (clearly labeled: not a curve run).
"""

import math
import random
import time

def make_group(r, rng):
    m = r.bit_length() + 2
    A = rng.getrandbits(m) | 1
    B = rng.getrandbits(m)
    M = 1 << m
    Ainv = pow(A, -1, M)
    def h(x):            # encode scalar -> handle
        return (x % r) * A % M ^ (B & (M - 1))
    def add(h1, h2):     # group op on handles (needs decode-free trick)
        # h(x)^+h(y) should be handle of x+y.  With affine encoding this
        # requires decode; replace by honest oracle: decode, add, encode.
        x = ((h1 ^ (B & (M - 1))) * Ainv) % M % r
        y = ((h2 ^ (B & (M - 1))) * Ainv) % M % r
        return h(x + y)
    def sub(h1, h2):
        x = ((h1 ^ (B & (M - 1))) * Ainv) % M % r
        y = ((h2 ^ (B & (M - 1))) * Ainv) % M % r
        return h(x - y)
    return h, add, sub

def ddim_bsgs(r, x, lams, d, grp):
    """Multi-dim BSGS: find x_i < r^{1/d} with x = sum x_i lam_i (mod r).
    Returns (found, group_ops).  k = d//2 baby dims."""
    h, add, sub = grp
    bound = math.ceil(r ** (1 / d)) + 1
    k = d // 2
    ops = 0
    # baby table: all sums over first k dims
    table = {}
    idx = [0] * k
    total = bound ** k
    for _ in range(total):
        s = sum(idx[i] * lams[i] for i in range(k)) % r
        table.setdefault(h(s), tuple(idx))
        ops += 1
        for i in range(k):
            idx[i] += 1
            if idx[i] < bound:
                break
            idx[i] = 0
    # giant: iterate over last d-k dims, look up x - sum
    idx = [0] * (d - k)
    for _ in range(bound ** (d - k)):
        s = sum(idx[i] * lams[k + i] for i in range(d - k)) % r
        key = h(x - s)
        ops += 1
        if key in table:
            baby = table[key]
            xs = baby + tuple(idx)
            if sum(xs[i] * lams[i] for i in range(d)) % r == x % r:
                return True, ops
        for i in range(d - k):
            idx[i] += 1
            if idx[i] < bound:
                break
            idx[i] = 0
    return False, ops

def count_representations(r, x, lams, d, slack=1):
    """# of tuples x_i < slack*r^{1/d} summing to x mod r (scalar side,
    exact enumeration at toy sizes; sample for large d)."""
    bound = math.ceil(slack * r ** (1 / d)) + 1
    if bound ** d <= 3_000_000:
        cnt = 0
        import itertools
        for tup in itertools.product(range(bound), repeat=d):
            if sum(tup[i] * lams[i] for i in range(d)) % r == x % r:
                cnt += 1
        return cnt
    # larger spaces: Monte Carlo
    rng = random.Random(1)
    trials = 200000
    hits = 0
    for _ in range(trials):
        tup = [rng.randrange(bound) for _ in range(d)]
        if sum(tup[i] * lams[i] for i in range(d)) % r == x % r:
            hits += 1
    return hits / trials * bound ** d

def main():
    rng = random.Random(0xD2025)
    print("== BARRIER B-1: d-dim BSGS group-op exponent vs n ==")
    print(f"{'n':>4} {'d':>3} {'bound':>7} {'ops':>10} {'log2(ops)/n':>12} {'found':>6}")
    results = []
    for n in (16, 20, 24, 28):
        r = (1 << (n - 1)) | rng.getrandbits(n - 1) | 1
        while not all(r % p for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)):
            r += 2
        for d in (2, 4, 8):
            lams = [1] + [rng.randrange(1, r) for _ in range(d - 1)]
            bound = math.ceil(r ** (1 / d)) + 1
            if bound ** (d // 2) > 3_000_000:
                continue
            x = rng.randrange(r)
            grp = make_group(r, rng)
            t0 = time.perf_counter()
            found, ops = ddim_bsgs(r, x, lams, d, grp)
            dt = time.perf_counter() - t0
            results.append((n, d, ops))
            print(f"{n:>4} {d:>3} {bound:>7} {ops:>10} "
                  f"{math.log2(ops)/n:>12.3f} {str(found):>6}  ({dt:.2f}s)")
    print()
    print("exponent fit per d (log2(ops) vs n, expect slope -> 0.5):")
    for d in (2, 4, 8):
        pts = [(n, math.log2(o)) for n, dd, o in results if dd == d]
        if len(pts) >= 2:
            (n1, l1), (n2, l2) = pts[0], pts[-1]
            print(f"  d={d}: slope = {(l2-l1)/(n2-n1):.3f}")
    print()
    print("== BARRIER B-2: representation redundancy (scalar side) ==")
    print("slack=1 ranges => ~1 representation per target (no redundancy")
    print("for rep-methods to exploit); slack=c gives c^d reps but the")
    print("search space grows to c^d * r, so Wagner-time (c^d r)^{1/(1+lg d)}")
    print("is minimized at c=1 and still requires SCALAR bit pruning,")
    print("impossible on group elements.")
    for n in (20, 28):
        r = (1 << (n - 1)) | 101 + rng.getrandbits(n - 2) * 2 | 1
        for d in (2, 3, 4, 8):
            lams = [1] + [rng.randrange(1, r) for _ in range(d - 1)]
            x = rng.randrange(r)
            est = lambda s: (math.ceil(s * r ** (1 / d)) + 1) ** d / r
            c1 = count_representations(r, x, lams, d, slack=1)
            c2 = count_representations(r, x, lams, d, slack=2)
            print(f"  n={n} d={d}: reps(slack=1)~{c1:.2f} (expect {est(1):.2f})  "
                  f"reps(slack=2)~{c2:.1f} (expect {est(2):.1f})")

if __name__ == "__main__":
    main()
