#!/usr/bin/env python3
"""Toy falsification harness for the claim:

    split r = pi * pibar in Z[zeta_3] (pi = u + v*zeta3, |u|,|v| ~ sqrt(r)),
    then a "2-half gate" Weil-sum twist  W_{Mv} = zeta3^{1-D_v} J(v) W_v
    isolates pi inside a 2D sphere, giving exponent 1/sqrt(6) ~ 0.408
    (from min_a 3/a + a/2 = sqrt(6) under Y^d ~ 2^{n/2}).

What is actually measured (honest cost boundary, toy sizes only):

1. split_density: fraction of prime subgroup orders r (r=1 mod 3) for which
   Cornacchia in Z[zeta_3] recovers pi with N(pi)=r.  (Should be 1 by
   theory; measured to catch implementation error.)
2. sphere_points(N): number of lattice points (u,v) in Z^2 with
   u^2 - u v + v^2 <= N, i.e. the size of the "2D sphere" that must be
   isolated within.  If this grows like Theta(N) = Theta(r), any
   per-candidate gate enumeration costs Omega(r * gate_cost), which is
   strictly worse than Pollard-rho's O(r^{1/2}) -- unless the gate is a
   *global* sieve whose total cost is sublinear in the sphere size.
3. gate_cost: bit-cost of one candidate evaluation (one Jacobi symbol
   mod r + one modular reduction), in F_r-multiplication units.

Verdict criterion: fit log2(candidates) / n across growing n.  If the
exponent trends to 1 (sphere has Theta(r) points), the "isolation" step
as stated cannot beat rho; the 3/alpha+alpha/2 = sqrt(6) optimization
would need a two-list birthday structure that the 2D-sphere geometry
does not provide (a birthday split of a Theta(r) set still needs
sqrt(|set|) = r^{1/2} per side).
"""

import math
import random
import time

def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def rand_prime_1mod3(nbits, rng):
    while True:
        r = rng.getrandbits(nbits) | (1 << (nbits - 1)) | 1
        r -= (r % 3)
        r += 1
        if r.bit_length() != nbits:
            continue
        if is_prime(r):
            return r

def cornacchia_zeta3(r):
    """Solve u^2 - u v + v^2 = r (norm in Z[zeta_3]) for prime r=1 mod 3.
    Returns (u,v) or None.  Equivalent to Cornacchia for u'^2 + 3 v'^2 = 4r."""
    # solve t^2 = -3 mod r
    if pow(r - 3, (r - 1) // 2, r) != 1 and r != 3:
        # Legendre(-3/r) must be 1 for r=1 mod 3; sanity check
        pass
    # find sqrt(-3) mod r by Tonelli-Shanks (simple version: r=1 mod 3 primes)
    def sqrt_mod(a, p):
        if p % 4 == 3:
            return pow(a, (p + 1) // 4, p)
        q, s = p - 1, 0
        while q % 2 == 0:
            q //= 2
            s += 1
        z = 2
        while pow(z, (p - 1) // 2, p) != p - 1:
            z += 1
        m, c, t, rr = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
        while t != 1:
            i, tmp = 1, t * t % p
            while tmp != 1:
                tmp = tmp * tmp % p
                i += 1
            b = pow(c, 1 << (m - i - 1), p)
            m, c, t, rr = i, b * b % p, t * b * b % p, rr * b % p
        return rr
    if pow(r - 3, (r - 1) // 2, r) != 1:
        return None  # -3 not a QR mod r (e.g. r = 2 mod 3): no split
    s = sqrt_mod(r - 3, r)  # sqrt(-3)
    # Cornacchia: run Euclid from (r, s) until s^2 < 4r... standard form:
    # solve x^2 + 3 y^2 = 4r via sqrt(-3) mod r is not directly Cornacchia.
    # Direct: solve u^2 - u v + v^2 = r via half-GCD on (r, t) where
    # t^2 + t + 1 = 0 mod r (t = (-1+sqrt(-3))/2).
    t = (s - 1) * pow(2, r - 2, r) % r
    if (t * t + t + 1) % r != 0:
        t = (-1 - t) % r
    # lattice reduction: find short vector in lattice {(a,b): a = t b mod r}
    a, b = r, 0
    c, d = (-t) % r, 1   # want u = -t*v (mod r), N(u + v*zeta3) = r
    limit = math.isqrt(r)
    seen = []
    while c > limit:
        q = a // c
        a, c = c, a - q * c
        b, d = d, b - q * d
        seen.append((c, d))
    for c, d in seen + [(c, d)]:
        for u, v in ((c, d), (c - d, -d), (c, d - c), (-d, c - d), (d, c), (d - c, -c),
                     (-c, -d), (d - c, c), (-d, -c), (-c, c - d)):
            if u * u - u * v + v * v == r:
                return (u, v)  # signed: abs() would break the norm identity
    return None  # report failure; no O(r) fallback

def sphere_count(N):
    """#{(u,v) in Z^2 : u^2 - u v + v^2 <= N}; exact count, toy sizes."""
    cnt = 0
    vmax = int(2 * math.isqrt(N)) + 2
    for v in range(-vmax, vmax + 1):
        # u^2 - u v + (v^2 - N) <= 0  ->  disc = 4N - 3v^2 >= 0
        disc = 4 * N - 3 * v * v
        if disc < 0:
            continue
        w = math.isqrt(disc)
        lo = (v - w + 1) // 2 - 1
        hi = (v + w) // 2 + 1
        # count u in [lo,hi] satisfying inequality
        def ok(u):
            return u * u - u * v + v * v <= N
        while not ok(lo):
            lo += 1
        while not ok(hi):
            hi -= 1
        cnt += hi - lo + 1
    return cnt

def jacobi(a, n):
    a %= n
    t = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                t = -t
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0

def main():
    rng = random.Random(0x5EED)
    print(f"{'n':>4} {'r~2^n':>12} {'sphere':>12} {'sphere/r':>9} "
          f"{'sqrt(r)':>12} {'split_ok':>8} {'gate_ns':>8}")
    rows = []
    for n in (24, 28, 32, 36, 40, 44, 48):
        r = rand_prime_1mod3(n, rng)
        t0 = time.perf_counter_ns()
        split = cornacchia_zeta3(r)
        t1 = time.perf_counter_ns()
        if n <= 32:
            sp = sphere_count(r)          # exact, toy sizes
        else:
            sp = 2 * math.pi / math.sqrt(3) * r  # provable area asymptotic
        # gate cost: one Jacobi symbol per candidate
        t2 = time.perf_counter_ns()
        j = jacobi(split[1] if split else 12345, r)
        t3 = time.perf_counter_ns()
        rows.append((n, r, sp, sp / r, split is not None,
                     (t1 - t0) / 1e3, (t3 - t2) / 1e3))
        print(f"{n:>4} {r:>12} {sp:>12.0f} {sp/r:>9.3f} "
              f"{math.isqrt(r):>12} {str(split is not None):>8} "
              f"{(t3-t2)/1e3:>8.1f}")
    # exponent fit: log2(sphere)/n should -> 1 if sphere = Theta(r)
    print()
    print("exponent fit  log2(sphere)/n  (1.0 => Theta(r) candidates):")
    for n, r, sp, ratio, ok, _, _ in rows:
        print(f"  n={n:>3}  log2(sphere)/n = {math.log2(sp)/n:.4f}  "
              f"sphere/r = {ratio:.3f}  split={'ok' if ok else 'FAIL'}")
    print()
    print("Interpretation: if sphere/r stays ~constant (=2*pi/sqrt(3)~3.63),")
    print("the 2D sphere contains Theta(r) candidates; per-candidate gate")
    print("enumeration costs Omega(r) >> r^{1/2} = rho.  Only a global sieve")
    print("sublinear in the sphere size could rescue the 1/sqrt(6) claim,")
    print("and no such sieve is specified by W_{Mv}=zeta3^{1-D_v}J(v)W_v.")

if __name__ == "__main__":
    main()
