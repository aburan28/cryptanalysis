#!/usr/bin/env sage
"""j=1728 (CM by Z[i]) companion to the j=0 exhaustive closure.

Claims under test (all toy, n <= 26 bits, real curves):

PART 1 (identity): split r = pi*pibar in Z[i], pi = u + v*i, N(pi)=r
  (needs r = 1 mod 4).  Then lam = -u/v mod r satisfies lam^2 = -1, the
  endomorphism psi(x,y) = (-x, i*y) (i^2 = -1 in F_p, requires
  p = 1 mod 4) acts as psi(P) = lam*P on E[r], and (u + v*psi)(P) = O.
  The unit group Z[i]^* = {+/-1, +/-i} has order 4 and INCLUDES -1
  (psi^2 = [-1]), so the cheap orbit is {P, psiP, psi^2P, psi^3P} =
  {+/-P, +/-psiP}: m = 4, rho constant sqrt(pi r / 8) vs j=0's
  sqrt(pi r / 12).

PART 2 (orbit maximality, exhaustive): scan all non-unit alpha in Z[i]
  with N(alpha)^m >=~ r for m <= 24; compute ord_r(alpha mod r).  Any
  order > 4 found still pays muls for canon (not a coordinate
  automorphism), so the 4-orbit is the maximal CHEAP orbit.

PART 3 (inert-prime theorem, j=1728 analog of j=0 Part C):
  #E(F_p) = N_{Q(i)/Q}(1 - pi_p); primes r = 3 mod 4 are inert in Z[i],
  hence divide #E to EVEN order.  Verify on 300 random j=1728 curves:
  zero odd-multiplicity r = 3 mod 4 factors.  Consequence: every large
  prime subgroup of a j=1728 curve over F_p (p = 1 mod 4) is
  automatically r = 1 mod 4: the Z[i] split is unconditional.

PART 4 (benchmark): vanilla rho vs 4-orbit rho, same natural target;
  expect ratio ~ 2 (= sqrt(4)) and orbit-ops ~ sqrt(pi r / 8).

Edge case: j=1728 curves over F_p with p = 3 mod 4 are supersingular
(excluded regime); we only use p = 1 mod 4.
"""

from sage.all import GF, EllipticCurve, Integers, is_prime, factor
import math, random

def cornacchia_zi(q):
    """u^2 + v^2 = q for prime q = 1 mod 4.  Returns (u, v)."""
    R = Integers(q)
    s = int(R(-1).sqrt())
    a, b = q, 0
    c, d = s, 1
    lim = math.isqrt(q)
    while c > lim:
        k = a // c
        a, c = c, a - k * c
        b, d = d, b - k * d
    if c * c + d * d == q:
        return c, d
    # sometimes the first sub-limit remainder needs sign/orientation tries
    for u, v in ((c, d), (c, -d), (d, c), (d, -c), (-c, d)):
        if u * u + v * v == q:
            return u, v
    return None

def find_j1728_curve(nbits, rng, need_r_mod4=1):
    """p = 1 mod 4, E: y^2 = x^3 + a x, large prime r | #E, r = 1 mod 4."""
    while True:
        p = int(rng.randrange(2**(nbits-1), 2**nbits)) | 1
        p += (1 - p) % 4
        if p % 2 == 0:
            p += 4
        while p % 4 != 1 or not is_prime(p):
            p += 8
        F = GF(p)
        for a in list(range(2, 25)) + [int(F.random_element()) for _ in range(8)]:
            E = EllipticCurve(F, [a, 0])
            N = E.order()
            for f_, e in factor(N):
                r = int(f_)
                if (r.bit_length() >= nbits - 3 and is_prime(r)
                        and r % 4 == need_r_mod4):
                    return p, a, r, E, N

def part1(nbits_list, rng):
    print("== PART 1: pi-annihilation on j=1728: (u + v*psi)(P) = O ==")
    for nb in nbits_list:
        p, a, r, E, N = find_j1728_curve(nb, rng)
        u, v = cornacchia_zi(r)
        R = Integers(r)
        lam = int(R(-u) / v)
        assert (lam * lam + 1) % r == 0
        F = GF(p)
        ii = int(F(-1).sqrt())
        h = N // r
        P = h * E.random_point()
        while P.is_zero():
            P = h * E.random_point()
        psiP = E(-P[0], ii * P[1])
        ok_eigen = (psiP == lam * P)
        if not ok_eigen and psiP == (-lam) * P:
            lam = (-lam) % r   # other root of -1: matching prime above r
            u, v = u, (-v) % r
            ok_eigen = True
        ok_psi2 = (E(-psiP[0], ii * psiP[1]) == -P)
        uu = int(u); vv = int(v) % r
        ann = uu * P + vv * psiP
        print(f"  n={nb} p={p} r={r}")
        print(f"    pi={u}+{v}*i  N=r ok; lam^2=-1 mod r; "
              f"psi(P)=lam*P: {ok_eigen}; psi^2=-1: {ok_psi2}; "
              f"(u+v*psi)(P)=O: {ann.is_zero()}")

def part2(r):
    print("== PART 2: exhaustive scan, non-unit alpha in Z[i], small ord mod r ==")
    R = Integers(r)
    lam = None
    for c in range(2, r):
        if (c * c + 1) % r == 0:
            lam = c
            break
    any_found = False
    for m in (1, 2, 3, 4, 6, 8, 12, 24):
        nmax = int(r ** (1.0 / m)) + 3
        amax = math.isqrt(nmax) + 2
        best = None
        for a in range(-amax, amax + 1):
            for b in range(-amax, amax + 1):
                Nn = a * a + b * b
                if Nn == 0 or Nn > nmax:
                    continue
                s = (a + b * lam) % r
                if s == 0:
                    continue
                o = R(s).multiplicative_order()
                if 4 < o <= 24:
                    best = (a, b, Nn, o)
                    any_found = True
        print(f"  m={m:>2}: N(alpha)<={nmax} -> non-unit order in (4,24]: {best}")
    if not any_found:
        print("  none found: 4-orbit maximal among cheap orbits (as expected);")
    else:
        print("  note: any found alpha is NOT a coordinate automorphism;")
        print("  canon costs ord(alpha) muls/step, erasing the sqrt gain.")

def part3(rng):
    print("== PART 3: inert primes r=3 mod 4 divide #E(j=1728) to even order ==")
    nb = 18
    bad = tot = curves = 0
    for _ in range(300):
        p = int(rng.randrange(2**(nb-1), 2**nb)) | 1
        p += (1 - p) % 4
        if p % 2 == 0:
            p += 4
        while p % 4 != 1 or not is_prime(p):
            p += 8
        F = GF(p)
        E = EllipticCurve(F, [int(rng.randrange(2, 50)), 0])
        N = E.order()
        curves += 1
        for f_, e in factor(N):
            r = int(f_)
            if r % 4 == 3:
                tot += 1
                if e % 2 == 1:
                    bad += 1
                    print("  COUNTEREXAMPLE", p, r, e)
    print(f"  {curves} curves; primes r=3 mod 4 | #E: {tot}; odd multiplicity: {bad}")
    print("  => large subgroups of j=1728 (p=1 mod 4) are automatically r=1 mod 4")

def part4(nbits_list, rng):
    print("== PART 4: vanilla vs 4-orbit rho, same natural target ==")
    print(f"{'n':>4} {'vanilla':>9} {'orbit4':>9} {'ratio':>6} {'theory4':>8}")
    for nb in nbits_list:
        p, a, r, E, N = find_j1728_curve(nb, rng)
        F = GF(p)
        ii = int(F(-1).sqrt())
        h = N // r
        G = h * E.random_point()
        while G.is_zero():
            G = h * E.random_point()
        x = rng.randrange(2, r)
        Q = x * G
        mx = 25 * math.isqrt(r)
        # vanilla
        def vstep(c, X):
            hh = int(X[0]) % 3
            if hh == 0: return (c + 1) % r, X + G
            if hh == 1: return (2 * c) % r, 2 * X
            return c, X + Q
        a_, A = 1, G
        b_, B = 1, G
        o1 = 0
        while o1 < mx:
            a_, A = vstep(a_, A); o1 += 1
            b_, B = vstep(*vstep(b_, B)); o1 += 2
            if A == B:
                break
        # 4-orbit
        def canon(X):
            Y = E(-X[0], ii * X[1])
            Z = -X
            W = -Y
            best = X
            for V in (Y, Z, W):
                if int(V[0]) < int(best[0]):
                    best = V
            return best
        def ostep(c, X):
            C = canon(X)
            hh = int(C[0]) % 3
            if hh == 0: return (c + 1) % r, C + G
            if hh == 1: return (2 * c) % r, 2 * C
            return c, C + Q
        a_, A = 1, G
        b_, B = 1, G
        o2 = 0
        while o2 < mx:
            a_, A = ostep(a_, A); o2 += 1
            b_, B = ostep(*ostep(b_, B)); o2 += 2
            if canon(A) == canon(B):
                break
        th = math.sqrt(math.pi * r / 8)
        print(f"{nb:>4} {o1:>9} {o2:>9} {float(o1)/float(o2):>6.2f} {float(th):>8.0f}"
              f"   (orbit4/theory={float(o2)/float(th):.2f})")

def main():
    rng = random.Random(int(0x1728))
    part1((18, 22, 26), rng)
    print()
    # r for part 2: a 1-mod-4 prime ~ 20 bits
    r = 786449
    assert r % 4 == 1 and is_prime(r)
    part2(r)
    print()
    part3(rng)
    print()
    part4((18, 22), rng)

main()
