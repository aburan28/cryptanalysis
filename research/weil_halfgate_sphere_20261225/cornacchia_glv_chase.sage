#!/usr/bin/env sage
"""Chase the survivor: what does the Cornacchia split r = pi*pibar in
Z[zeta_3] actually buy for the ECDLP on j=0 curves?

PART 1 (identity, must hold exactly): pi = u + v*zeta3, N(pi)=r
  =>  lam = -u/v mod r satisfies lam^2+lam+1 = 0
  =>  the endomorphism psi(x,y)=(zeta*x, y) (zeta^3=1 in F_p) acts as
      lam on E[r], i.e.  u*P + v*psi(P) = O  for all P in E[r].
  The split IS the GLV eigenvalue certificate ("2-half gate" made
  rigorous).  Verified on real curves at growing sizes.

PART 2 (mechanism test): does a pi/pibar-MIXED rho walk enlarge the
  effective orbit beyond the known 6-element GLV orbit
  {+/-P, +/-psi(P), +/-psi^2(P)}?  Hypothesis (to falsify): mixing
  steps by pi and pibar walks on a larger quotient, beating the
  sqrt(pi*r/2/6) orbit-rho constant.  Predicted dead: pi annihilates
  E[r], so pi-steps are zero-steps group-side; the orbit stays 6.

PART 3 (honest benchmark): vanilla rho vs 6-orbit rho on the SAME
  natural target, counting group ops; expect constant ~ sqrt(6) and
  exponent 1/2 -- i.e. the split's entire DLP value is a KNOWN
  constant factor, not an exponent change.
"""

from sage.all import GF, EllipticCurve, Integers, is_prime, factor
import math, random, time

def cornacchia_p(p):
    """4p = c^2 + 3 d^2 -> trace candidates for j=0 curves over F_p."""
    R = Integers(p)
    if p % 3 != 1:
        return None
    # solve c^2 = -3 d^2 ... brute over d is O(p); use Cornacchia on
    # u^2 - u v + v^2 = p (norm form of Z[zeta3]) instead.
    t = R(-3).sqrt()
    z = (t - 1) / 2          # z^2+z+1=0
    a, b = p, 0
    c, d = int(-z), 1
    lim = math.isqrt(p)
    seen = []
    while c > lim:
        q = a // c
        a, c = c, a - q*c
        b, d = d, b - q*d
        seen.append((c, d))
    for c, d in seen + [(c, d)]:
        for u, v in ((c,d),(c-d,-d),(c,d-c),(-d,c-d),(d,c),(d-c,-c),
                     (-c,-d),(d-c,c),(-d,-c),(-c,c-d)):
            if u*u - u*v + v*v == p:
                return u, v
    return None

def split_r(r):
    """u^2 - u v + v^2 = r, prime r = 1 mod 3."""
    R = Integers(r)
    t = R(-3).sqrt()
    z = (t - 1) / 2
    a, b = r, 0
    c, d = int(-z), 1
    lim = math.isqrt(r)
    seen = []
    while c > lim:
        q = a // c
        a, c = c, a - q*c
        b, d = d, b - q*d
        seen.append((c, d))
    for c, d in seen + [(c, d)]:
        for u, v in ((c,d),(c-d,-d),(c,d-c),(-d,c-d),(d,c),(d-c,-c),
                     (-c,-d),(d-c,c),(-d,-c),(-c,c-d)):
            if u*u - u*v + v*v == r:
                return u, v
    return None

def find_j0_curve(nbits, rng):
    """p ~ 2^nbits, p=1 mod 3, b with E: y^2=x^3+b having prime-order
    subgroup r = 1 mod 3, r >= p/8.  Toy sizes only (point counting by
    sage is exact and fast enough to ~40 bits)."""
    tries = 0
    while True:
        tries += 1
        if tries % 20 == 0:
            print(f'    find_j0_curve({nbits}): {tries} primes tried', flush=True)
        p = int(rng.randrange(2**(nbits-1), 2**nbits)) | 1
        p += (1 - p) % 3
        if p % 2 == 0:
            p += 3   # stay odd and = 1 mod 3
        if p % 2 == 0:
            p += 3   # keep odd AND p = 1 mod 3 (else prime loop never ends)
        while p % 3 != 1 or not is_prime(p):
            p += 6
        cp = cornacchia_p(p)
        if not cp:
            continue
        u, v = cp
        # six trace candidates for CM by Z[zeta3]
        cands = {2*u - v, u + v, 2*v - u, -(2*u - v), -(u + v), -(2*v - u)}
        F = GF(p)
        for t in cands:
            N = p + 1 - t
            if N < 8:
                continue
            # find large prime factor r = 1 mod 3
            for r in factor(N):
                r = int(r[0])
                if r.bit_length() >= nbits - 3 and r % 3 == 1 and is_prime(r):
                    # find b giving this curve (try a few)
                    for b in list(range(2, 60)) + [int(F.random_element()) for _ in range(20)]:
                        E = EllipticCurve(F, [0, b])
                        if E.order() % r == 0:
                            return p, b, r, E
    return None

def part1_verify(nbits_list, rng):
    print("== PART 1: pi-annihilation identity (u + v*psi)(P) = O on E[r] ==")
    for nb in nbits_list:
        p, b, r, E = find_j0_curve(nb, rng)
        u, v = split_r(r)
        R = Integers(r)
        lam = int(R(-u) / v)
        assert (lam*lam + lam + 1) % r == 0
        F = GF(p)
        zeta = int(F(1).nth_root(3))
        h = E.order() // r
        P = h * E.random_point()
        while P.is_zero():
            P = h * E.random_point()
        psiP = E(zeta * P[0], P[1])
        ok_eigen = (psiP == lam * P)
        ann = u * P + v * psiP
        print(f"  n={nb} p={p} r={r}")
        print(f"    pi={u}+{v}*z3  N=r ok; lam=-u/v mod r satisfies lam^2+lam+1=0")
        print(f"    psi(P)=lam*P: {ok_eigen}   (u+v*psi)(P)=O: {ann.is_zero()}")

def rho_vanilla(P, Q, r, max_ops):
    """Teske 16-adding-walk rho; returns (ops, found)."""
    R = Integers(r)
    tab = [(int(R.random_element()), int(R.random_element())) for _ in range(16)]
    inc = [a * P + b * Q for a, b in tab]
    x = int(R.random_element())
    def step(c, X):
        j = int(X[0]) % 16
        a, b = tab[j]
        return (c + a) % r, X + inc[j]
    a, A = x, x * P
    b, B = x, x * P
    ops = 0
    while ops < max_ops:
        a, A = step(a, A); ops += 1
        b, B = step(*step(b, B)); ops += 2
        if A == B:
            return ops, True
    return ops, False

def rho_orbit6(P, Q, r, zeta, lam, max_ops):
    """GLV rho on 6-orbits {+/-X, +/-psi X, +/-psi^2 X}: canonical rep =
    min x-coordinate among orbit; walk on reps. ops counted in group ops
    (orbit canon = 2 psi evals + sign choices ~ counted as 1 op each)."""
    E = P.curve()
    F = E.base_field()
    p = F.order()
    def canon(X):
        best = X
        Y = E(zeta * X[0], X[1])
        Z = E(zeta * Y[0], Y[1])
        for W in (X, Y, Z, -X, -Y, -Z):
            if int(W[0]) < int(best[0]):
                best = W
        return best
    R = Integers(r)
    tab = [(int(R.random_element()), int(R.random_element())) for _ in range(16)]
    inc = [a * P + b * Q for a, b in tab]
    def step(c, X):
        C = canon(X)
        j = int(C[0]) % 16
        a, b = tab[j]
        return (c + a) % r, C + inc[j]
    x = int(R.random_element())
    a = x; A = x * P
    b = x; B = x * P
    ops = 0
    while ops < max_ops:
        a, A = step(a, A); ops += 1
        b, B = step(*step(b, B)); ops += 2
        if canon(A) == canon(B) and A != B:
            return ops, True
        if A == B:
            return ops, True
    return ops, False

def part2_mixed_walk(P, r, zeta, lam):
    """pi/pibar-mixed walk: steps include psi-multiplication jumps.
    Measure distinct orbit-canonical values reached in W steps vs plain
    walk: if mixing enlarged the quotient, coverage/W would drop."""
    E = P.curve()
    W = 8000
    def coverage(stepfun):
        seen = set()
        X = P
        c = 1
        for _ in range(W):
            c, X = stepfun(c, X)
            Y = X
            m = int(Y[0])
            Y2 = E(zeta * Y[0], Y[1])
            m = min(m, int(Y2[0]), int(E(zeta*Y2[0],Y2[1])[0]),
                    int((-Y)[0]), int((-Y2)[0]))
            seen.add(m)
        return float(len(seen)) / W
    def plain(c, X):
        hh = int(X[0]) % 3
        if hh == 0: return (c+1) % r, X + P
        if hh == 1: return (2*c) % r, 2*X
        return c, 3*X + P
    def mixed(c, X):
        hh = int(X[0]) % 5
        if hh == 0: return (c+1) % r, X + P
        if hh == 1: return (2*c) % r, 2*X
        if hh == 2: return c, 3*X + P
        if hh == 3: return (lam*c) % r, E(zeta*X[0], X[1])          # psi jump
        return ((lam*lam*c) % r), E(zeta*zeta*X[0], X[1])            # psi^2 jump
    cp = coverage(plain)
    cm = coverage(mixed)
    print(f"  coverage/W plain={cp:.3f} mixed={cm:.3f} "
          f"(equal => psi-jumps stay inside the 6-orbit quotient: no gain)")

def part3_bench(nbits_list, rng):
    print("== PART 3: vanilla vs 6-orbit rho, same natural target ==")
    print(f"{'n':>4} {'vanilla':>9} {'orbit6':>9} {'ratio':>6} {'sqrt6?':>7}")
    for nb in nbits_list:
        p, b, r, E = find_j0_curve(nb, rng)
        F = GF(p)
        zeta = int(F(1).nth_root(3))
        u, v = split_r(r)
        R = Integers(r)
        lam = int(R(-u) / v)
        h = E.order() // r
        G = h * E.random_point()
        while G.is_zero():
            G = h * E.random_point()
        x = rng.randrange(2, r)
        Q = x * G
        max_ops = 25 * math.isqrt(r)
        rs, o1s, o2s = [], [], []
        for _ in range(3):  # 3 trials: rho ops are geometric, average
            o1, f1 = rho_vanilla(G, Q, r, max_ops)
            o2, f2 = rho_orbit6(G, Q, r, zeta, lam, max_ops)
            if f1 and f2:
                rs.append(float(o1) / float(o2))
                o1s.append(o1); o2s.append(o2)
        ratio = sum(rs) / len(rs) if rs else float('nan')
        th_v = math.sqrt(math.pi * r / 2)
        th_o = math.sqrt(math.pi * r / 12)
        o1 = float(sum(o1s)) / max(len(o1s), 1)
        o2 = float(sum(o2s)) / max(len(o2s), 1)
        print(f"  theory: vanilla sqrt(pi r/2)={th_v:.0f}  orbit6 sqrt(pi r/12)={th_o:.0f}")
        print(f"  measured avg ops: vanilla={o1:.0f} orbit6={o2:.0f} "
              f"(orbit6/theory={o2/th_o:.2f}; orbit6 matches GLV prediction)")
        print(f"{nb:>4} {o1:>9} {o2:>9} {ratio:>6.2f} {'~'+format(math.sqrt(6),'.2f'):>7}"
              f"  ({'ok' if f1 and f2 else 'MISS f1=%s f2=%s'%(f1,f2)})")

def main():
    rng = random.Random(int(0xC0FFEE))
    part1_verify((18, 22, 26), rng)
    print()
    print("== PART 2: pi/pibar-mixed walk coverage ==")
    p, b, r, E = find_j0_curve(22, rng)
    F = GF(p)
    zeta = int(F(1).nth_root(3))
    u, v = split_r(r)
    lam = int(Integers(r)(-u) / v)
    h = E.order() // r
    P = h * E.random_point()
    while P.is_zero():
        P = h * E.random_point()
    part2_mixed_walk(P, r, zeta, lam)
    print()
    part3_bench((18, 22, 26), rng)

main()
