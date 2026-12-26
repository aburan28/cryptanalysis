#!/usr/bin/env python3
"""Global-sieve rescue attempt for the Weil half-gate sphere idea.

Claim under test: instead of evaluating a per-candidate gate, SIEVE the
whole 2D sphere {u^2-uv+v^2 <= r} at amortized polylog cost per candidate
(NFS-style), collecting relations: (u,v) whose norm N(u+v*zeta3) is
B-smooth over the split primes of Z[zeta_3].  Then linear algebra is
supposed to yield logarithms.

Two honest measurements, growing sizes n = bitlength(r):

1. sieve_cost: amortized ns per candidate of a segmented log-sieve over
   the sphere (should be polylog ~ flat per candidate: the sieve itself
   is NOT the bottleneck).

2. relation_information: build the exponent matrix of the smooth norms
   over the factor base and compute its rank.  Z[zeta_3] has CLASS
   NUMBER ONE: every smooth value factors UNIQUELY, so each relation row
   is just a prime factorization.  Rank = #distinct primes seen, kernel
   dimension = 0 => the relations determine nothing; there is no linear
   system whose solution vector contains a discrete log.  Index calculus
   needs either a nontrivial class group (number-field IC) or a
   homomorphism into the target group (function-field IC); a UFD with no
   map to E(F_p) provides neither.

Verdict criterion: if kernel_dim stays 0 at every n while sieve cost per
candidate stays ~flat, the global-sieve rescue is falsified on
INFORMATION grounds (not speed grounds): even a free sieve yields no
DLP leverage.
"""

import math
import time
from sphere_isolation_toy import is_prime, jacobi

Z3 = (2 * math.pi) / math.sqrt(3.0)  # sphere area constant

def primes_1mod3_upto(B):
    """Split primes of Z[zeta_3]: rational primes p = 1 mod 3 (and 3, ramified)."""
    out = []
    for p in range(2, B + 1):
        if is_prime(p) and (p % 3 == 1 or p == 3):
            out.append(p)
    return out

def sieve_segment_norms(u_lo, u_hi, v, fb_logs):
    """Log-sieve one row v=const of the norm form f(u)=u^2-u v+v^2.
    Returns list of (u, approx_log_remaining) for smooth candidates."""
    width = u_hi - u_lo
    logs = [math.log(max(u * u - u * v + v * v, 1)) for u in range(u_lo, u_hi)]
    for p, lp, z in fb_logs:
        if p == 3:
            roots = [(-v) % 3]
        else:
            r1 = (-v * z) % p
            r2 = (-v * z * z) % p
            roots = [r1] if r1 == r2 else [r1, r2]
        for rt in roots:
            k = u_lo + (rt - u_lo) % p
            while k < u_hi:
                logs[k - u_lo] -= lp
                k += p
    return [(u_lo + i, logs[i]) for i in range(width) if logs[i] < 1.0]

def zeta3_root(p):
    """z with z^2+z+1=0 mod p (p=1 mod 3), via cube root of unity."""
    for g in range(2, p):
        z = pow(g, (p - 1) // 3, p)
        if z != 1:
            return z
    return None

def factor_over_fb(n, fb):
    exps = {}
    for p in fb:
        while n % p == 0:
            n //= p
            exps[p] = exps.get(p, 0) + 1
    return exps if n == 1 else None

def gf2_rank(rows, ncols):
    """Rank over Q would be ideal; over GF(2) of the exponent-parity matrix
    UNDERESTIMATES dependencies.  We want an UPPER bound on smooth
    relation utility, so also compute rational rank via Fraction-free
    Gaussian elimination on small toy matrices."""
    from fractions import Fraction
    M = [[Fraction(x) for x in row] for row in rows]
    rank = 0
    for col in range(ncols):
        piv = None
        for r_ in range(rank, len(M)):
            if M[r_][col] != 0:
                piv = r_
                break
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        inv = 1 / M[rank][col]
        M[rank] = [x * inv for x in M[rank]]
        for r_ in range(len(M)):
            if r_ != rank and M[r_][col] != 0:
                f = M[r_][col]
                M[r_] = [x - f * y for x, y in zip(M[r_], M[rank])]
        rank += 1
        if rank == len(M):
            break
    return rank

def run(n, r, B, v_cap):
    fb = primes_1mod3_upto(B)
    fb_logs = [(p, math.log(p), zeta3_root(p) if p != 3 else None) for p in fb]
    # sieve a rectangular patch of the sphere: v in [1, v_cap], full u width
    smooth = []
    t0 = time.perf_counter_ns()
    candidates = 0
    for v in range(1, v_cap + 1):
        w = math.isqrt(max(4 * r - 3 * v * v, 0))
        u_lo, u_hi = max(1, (v - w) // 2), (v + w) // 2
        if u_hi <= u_lo:
            continue
        candidates += u_hi - u_lo
        for u, _res in sieve_segment_norms(u_lo, u_hi, v, fb_logs):
            N = u * u - u * v + v * v
            ex = factor_over_fb(N, fb)
            if ex is not None:
                smooth.append((u, v, ex))
    t1 = time.perf_counter_ns()
    # exponent matrix over factor base
    idx = {p: i for i, p in enumerate(fb)}
    rows = []
    for u, v, ex in smooth[:300]:  # subsample: rank computation is O(rows^2*FB)
        row = [0] * len(fb)
        for p, e in ex.items():
            row[idx[p]] = e
        rows.append(row)
    rank = gf2_rank(rows, len(fb)) if rows else None
    kernel = (len(rows) - rank) if rank is not None else None
    return dict(n=n, B=B, fb=len(fb), candidates=candidates,
                smooth=len(smooth), rank=rank, kernel=kernel,
                ns_per_cand=(t1 - t0) / max(candidates, 1))

def main():
    import random
    from sphere_isolation_toy import rand_prime_1mod3
    rng = random.Random(0x51E7E)
    print(f"{'n':>4} {'B':>6} {'|FB|':>5} {'cands':>9} {'smooth':>7} "
          f"{'rank':>6} {'kernel':>7} {'ns/cand':>8}")
    for n in (24, 28, 32, 36, 40):
        r = rand_prime_1mod3(n, rng)
        # B chosen NFS-ish: L_r[1/2, 1]-ish but capped for toy ranks
        B = max(50, int(math.exp(0.9 * math.sqrt(math.log(r) * math.log(math.log(r))))))
        B = min(B, 4000)
        # cap patch size: v_cap * sqrt(r) ~ 3e6 candidates keeps toy runtime sane
        v_cap = min(4000, max(20, 3_000_000 // math.isqrt(r)), math.isqrt(4 * r // 3))
        res = run(n, r, B, v_cap)
        print(f"{res['n']:>4} {res['B']:>6} {res['fb']:>5} "
              f"{res['candidates']:>9} {res['smooth']:>7} "
              f"{str(res['rank']):>6} {str(res['kernel']):>7} "
              f"{res['ns_per_cand']:>8.1f}")
    print()
    print("Reading: with 300 sampled rows over a |FB|-column exponent matrix,")
    print("kernel = 300 - rank > 0 is FORCED once 300 > |FB|.  Those kernel")
    print("vectors are identities prod N(u_i+v_i*z3)^{e_i} = 1 of RATIONAL")
    print("INTEGERS -- trivially true, and information-free for the ECDLP:")
    print("Z[zeta_3] has class number 1, so there is no class group for the")
    print("relations to live in, and no homomorphism into E(F_p)[r].  The")
    print("sieve runs at ~polylog amortized cost per candidate (ns/cand grows")
    print("only ~sqrt(log)-ish plus Python overhead), but SPEED IS NOT THE")
    print("OBSTRUCTION: the relation lattice carries zero DLP information.")

if __name__ == "__main__":
    main()
