#!/usr/bin/env python3
"""A2 reopen experiment: CM small-D search for the mu_B splitter at the ECCp-131 prime.

Question (mythos-run-rho LEAD-A2-COST.md, "The one opening"):
at 131 bits the CM route has expected successes ~0.535 — about a coin flip that some
candidate trace t = p+1 (mod B), |t| <= 2*sqrt(p), has 4p - t^2 = D*f^2 with squarefree
D <= 10^6. This search decides it.

Method (inverted enumeration; the naive a2_cm.py loop is ~8e12 operations at this size):
    N_k = 4p - t^2,  t = p+1 - kB
    N_k = 0 (mod D)  <=>  (kB - (p+1))^2 = 4p (mod D)
For each squarefree D <= Dmax:
    factor D; solve u^2 = 4p mod l^e for each prime power (Tonelli-Shanks + Hensel for
    odd l; direct case analysis for l = 2); CRT the root classes; map to k-classes
    k = (u_root + p+1) * B^{-1} (mod D)  [gcd(B, D) = 1: B is prime > Dmax];
    for every k in the Hasse range |k| <= K = floor(2*sqrt(p)/B), test whether
    N_k / D is a perfect square.
A hit with squarefree D <= Dmax reopens A2 at 131 bits; no hit closes it at every size.

Hit validity: the order of discriminant Delta = t^2 - 4p = -D*f^2 exists (Delta = 0 or
1 mod 4) iff D = 3 (mod 4) or f is even; hits are flagged accordingly.

Prime: ECCp-131 from work/crypto/research/certicom131_rho_parity_20261023/pf64.h
    static const u64 P[3] = {0x194c43186b3abc0bull, 0x8e1d43f293469e33ull, 0x4ull};
Run: exp compute -- python3 search_cm131.py [--dmax 1000000] [--out hits.json]
"""
import argparse
import itertools
import json
import math
import sys
import time

P = 0x4 * (1 << 128) + 0x8E1D43F293469E33 * (1 << 64) + 0x194C43186B3ABC0B


# ---------------------------------------------------------------- number theory

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % sp == 0:
            return n == sp
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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


def icbrt(n: int) -> int:
    r = int(round(n ** (1.0 / 3.0)))
    while r ** 3 > n:
        r -= 1
    while (r + 1) ** 3 <= n:
        r += 1
    return r


def largest_prime_below(n: int) -> int:
    c = n - 1
    while not is_prime(c):
        c -= 1
    return c


def spf_table(limit: int):
    spf = list(range(limit + 1))
    i = 2
    while i * i <= limit:
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
        i += 1
    return spf


def factorize_squarefree(n: int, spf):
    """Return (fs, squarefree): fs = [(p, e)] factorisation."""
    fs = []
    squarefree = True
    while n > 1:
        p = spf[n]
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        fs.append((p, e))
        if e > 1:
            squarefree = False
    return fs, squarefree


def tonelli(a: int, p: int):
    """One square root of a mod odd prime p, or None if a is a non-residue."""
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c = s, pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i, x = 0, t
        while x != 1:
            x = x * x % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p
    return r


def roots_mod_odd_prime_power(a: int, l: int, e: int):
    """{u mod l^e : u^2 = a mod l^e}, l odd prime, gcd(a, l) = 1."""
    r = tonelli(a, l)
    if r is None:
        return set()
    pe = l
    roots = {r % l, (-r) % l}
    while pe < l ** e:
        pe2 = pe * l
        new = set()
        for root in roots:
            # Hensel: lift root (mod pe) by t*pe, t in [0, l); solve
            # (root^2 - a)/pe + 2*root*t = 0 (mod l); 2*root invertible (root != 0 mod l).
            c = ((root * root - a) // pe) % l
            t = (-c * pow(2 * root, -1, l)) % l
            new.add((root + t * pe) % pe2)
        roots = new
        pe = pe2
    return roots


def roots_mod_two_power(e: int):
    """{u mod 2^e : u^2 = 4P mod 2^e} for the ECCp-131 prime P (odd)."""
    if e == 1:
        return {0}            # u even
    if e == 2:
        return {0, 2}         # u^2 = 0 mod 4
    if e == 3:
        return {2, 6}         # u^2 = 4 mod 8  =>  u = 2 mod 4
    if P % 8 != 1:
        return set()          # e >= 4: v^2 = P mod 2^(e-2), v odd, needs P = 1 mod 8
    m = e - 2                 # >= 3 here (e >= 5)
    cur = {1, 3, 5, 7}        # all odd v satisfy v^2 = 1 = P (mod 8)
    pj = 8
    while pj < (1 << m):
        pj2 = pj * 2
        new = set()
        for root in cur:
            if (root * root - P) % pj2 == 0:
                new.add(root % pj2)
            r2 = (root + pj) % pj2
            if (r2 * r2 - P) % pj2 == 0:
                new.add(r2)
        cur = new
        pj = pj2
    roots = set()
    for v0 in cur:                      # v mod 2^m
        for uu in (2 * v0, 2 * v0 + (1 << m)):
            roots.add(uu % (1 << e))
    return roots


def crt(residues, moduli):
    res, mod = 0, 1
    for r, m in zip(residues, moduli):
        if mod > 1:
            t = ((r - res) * pow(mod, -1, m)) % m
            res += mod * t
            mod *= m
        else:
            res = r % m
            mod = m
    return res % mod, mod


def solve_linear(B: int, c: int, q: int):
    """{k mod q : B*k = c (mod q)} — general, works when gcd(B, q) > 1."""
    g = math.gcd(B, q)
    if c % g:
        return set()
    Bg, cg, qg = B // g, c // g, q // g
    k0 = (cg * pow(Bg, -1, qg)) % qg if qg > 1 else 0
    return {(k0 + j * qg) % q for j in range(g)}


# ---------------------------------------------------------------- main search

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dmax", type=int, default=1_000_000)
    ap.add_argument("--out", default="hits.json")
    ap.add_argument("--b", type=int, default=0,
                    help="override B (default: largest prime below icbrt(p))")
    args = ap.parse_args()

    t0 = time.time()
    B = args.b if args.b else largest_prime_below(icbrt(P))
    assert is_prime(B) and B ** 3 <= P and B > args.dmax, "B must be prime and > Dmax"
    isqrt4p = math.isqrt(4 * P)                 # floor(2*sqrt(p)), Hasse bound
    # |t| <= 2*sqrt(p) and t = p+1-kB  =>  k in [k_lo, k_hi], centred at (p+1)/B
    k_lo = (P + 1 - isqrt4p + B - 1) // B       # ceil((p+1-2*sqrt(p))/B)
    k_hi = (P + 1 + isqrt4p) // B               # floor((p+1+2*sqrt(p))/B)
    print(f"p    = {P}", file=sys.stderr)
    print(f"p    = 0x{P:033x}", file=sys.stderr)
    print(f"B    = {B} (prime; icbrt(p) = {icbrt(P)})", file=sys.stderr)
    print(f"k in [{k_lo}, {k_hi}]  -> {k_hi - k_lo + 1} candidate traces "
          f"(window |t| <= 2*sqrt(p))", file=sys.stderr)
    print(f"dmax = {args.dmax}", file=sys.stderr)

    spf = spf_table(args.dmax)
    four_p = 4 * P
    p1 = P + 1

    hits = []
    n_sqfree = 0
    n_cand = 0
    n_modviol = 0

    # D = 1 pass: 4p - t^2 a perfect square (discriminant -4, Gaussian case).
    # No congruence constraint: every k in the window is a candidate.
    k = k_lo
    while k <= k_hi:
        n_cand += 1
        t = p1 - k * B
        N = four_p - t * t
        if N > 0:
            f = math.isqrt(N)
            if f * f == N:
                hits.append({"k": k, "t": t, "D": 1, "f": f, "N": N,
                             "valid_discriminant": f % 2 == 0})
        k += 1

    for D in range(2, args.dmax + 1):
        fs, squarefree = factorize_squarefree(D, spf)
        if not squarefree:
            continue
        n_sqfree += 1

        # k-classes mod each prime power of D
        class_sets, mods = [], []
        ok = True
        for l, e in fs:
            u_roots = roots_mod_two_power(e) if l == 2 else roots_mod_odd_prime_power(four_p, l, e)
            if not u_roots:
                ok = False
                break
            q = l ** e
            # kB = u + (p+1) (mod q); general solve (gcd(B, q) = 1 here since
            # B is prime > Dmax, but solve_linear handles the general case)
            class_sets.append(set().union(
                *[solve_linear(B, u + p1, q) for u in u_roots]))
            mods.append(q)
        if not ok:
            continue

        # CRT every combination of root classes into k-classes mod D
        for combo in itertools.product(*class_sets):
            r0, _ = crt(list(combo), mods)
            # first k >= k_lo with k = r0 (mod D)
            k = k_lo + ((r0 - k_lo) % D)
            while k <= k_hi:
                n_cand += 1
                t = p1 - k * B
                N = four_p - t * t
                if N > 0:
                    if N % D:
                        n_modviol += 1  # construction guarantees D | N; nonzero = bug
                    else:
                        f2 = N // D
                        f = math.isqrt(f2)
                        if f * f == f2:
                            hits.append({
                                "k": k, "t": t, "D": D, "f": f, "N": N,
                                "valid_discriminant": (D % 4 == 3) or (f % 2 == 0),
                            })
                k += D

        if n_sqfree % 100_000 == 0:
            print(f"  ... D={D} sqfree={n_sqfree} cands={n_cand} hits={len(hits)} "
                  f"elapsed={time.time() - t0:.0f}s", file=sys.stderr)

    out = {
        "p": str(P), "B": B, "k_lo": k_lo, "k_hi": k_hi, "dmax": args.dmax,
        "d1_scanned": True,
        "squarefree_D_scanned": n_sqfree,
        "candidates_checked": n_cand,
        "mod_violations": n_modviol,
        "elapsed_seconds": round(time.time() - t0, 1),
        "hits": hits,
        "verdict": ("HIT: A2 reopens at 131 bits (build affordable; tower cost binding)"
                    if hits else
                    "NO HIT: A2 stays closed at every size (Dmax reached)"),
    }
    with open(args.out, "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()