#!/usr/bin/env python3
"""Exact 1-smooth density of the canonical generalized-Jacobian section.

Curve E/F_q : y^2 = x^3 - x, q prime.  For a kernel element
u = 1 + u_1 t + ... + u_d t^d  (d = m-1, t = x/y), the canonical divisor
representative is

    D = P + Z - T1 - T2 + div(U_u),   U_u = sum_k u_k t^k = P_u(t).

Its zero divisor is the pullback t^* div(P_u).  Since t : E -> P^1 has degree 2,
a root tau of P_u of degree e gives closed points of degree e when the fiber
quadratic splits over F_{q^e}, and degree 2e otherwise.

The representative is 1-smooth iff P_u splits completely over F_q and every
root tau != 0 has 1 + 4 tau^4 a square in F_q.  Let

    G = { tau in F_q^* : 1 + 4 tau^4 is a square }.

Then the number of 1-smooth representatives among the q^d units is
binomial(|G| + d, d), because P_u has constant term 1 and is determined by the
multiset of its roots in G, of size at most d.

This script checks that identity by brute force for several primes and compares
it with the complete-splitting count binomial(q+d-1,d).
"""

from itertools import product
from math import comb

PRIMES = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
ASYMPTOTIC_PRIMES = [1009, 10007, 100003, 1000003]


def is_square(a, q):
    a %= q
    return any((y * y - a) % q == 0 for y in range(q))


def poly_trim(a, q):
    a = [x % q for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def poly_divmod(a, b, q):
    a = poly_trim(a, q)
    b = poly_trim(b, q)
    inv = pow(b[-1], q - 2, q)
    quo = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        f = a[-1] * inv % q
        shift = len(a) - len(b)
        quo[shift] = f
        for i in range(len(b)):
            a[i + shift] = (a[i + shift] - f * b[i]) % q
        a = poly_trim(a, q)
    return poly_trim(quo, q), a


def roots_and_degree(P, q):
    """Return (list of distinct roots in F_q, remaining polynomial)."""
    P = poly_trim(P, q)
    roots = []
    for tau in range(q):
        if sum(c * pow(tau, i, q) for i, c in enumerate(P)) % q == 0:
            roots.append(tau)
            # divide out (t - tau)
            while True:
                quo, rem = poly_divmod(P, [(-tau) % q, 1], q)
                if not (len(rem) == 1 and rem[0] == 0):
                    break
                P = quo
    return roots, P


def splits_with_split_fibers(P, q):
    """True iff P splits over F_q and every nonzero root has a split fiber."""
    roots, rest = roots_and_degree(P, q)
    if len(rest) > 1:  # leftover irreducible factor of degree >= 2
        return False
    for tau in roots:
        if tau == 0:
            continue
        if not is_square(1 + 4 * pow(tau, 4, q), q):
            return False
    return True


def good_set(q):
    return [tau for tau in range(1, q) if is_square(1 + 4 * pow(tau, 4, q), q)]


def good_count_fast(q):
    c = 0
    for tau in range(1, q):
        a = (1 + 4 * pow(tau, 4, q)) % q
        if a == 0 or pow(a, (q - 1) // 2, q) == 1:
            c += 1
    return c


def asymptotic_rows(d=3):
    import math
    rows = []
    for q in ASYMPTOTIC_PRIMES:
        G = good_count_fast(q)
        rows.append({
            "q": q, "d": d, "good_roots": G,
            "good_fraction": G / q,
            "one_smooth_fraction": comb(G + d, d) / (q ** d),
            "limit": 1.0 / (2 ** d * math.factorial(d)),
        })
    return rows


def brute_force(q, d):
    n = 0
    for tail in product(range(q), repeat=d):
        P = [1] + list(tail)
        if splits_with_split_fibers(P, q):
            n += 1
    return n


def run():
    rows = []
    for q in PRIMES:
        for d in (1, 2, 3):
            g = len(good_set(q))
            exact = comb(g + d, d)
            brute = brute_force(q, d) if q ** d <= 2_000_000 else None
            complete = comb(q + d - 1, d)
            rows.append({
                "q": q,
                "d": d,
                "good_roots": g,
                "one_smooth_count": exact,
                "one_smooth_fraction": exact / (q ** d),
                "complete_split_count": complete,
                "complete_split_fraction": complete / (q ** d),
                "brute_force_count": brute,
                "brute_force_matches": (brute == exact) if brute is not None else None,
            })
    return rows


if __name__ == "__main__":
    import json
    import sys
    cells = run()
    asym = asymptotic_rows()
    out = sys.argv[1] if len(sys.argv) > 1 else "density_results.json"
    with open(out, "w") as fh:
        json.dump({"cells": cells, "asymptotic": asym}, fh, indent=2, sort_keys=True)
        fh.write("\n")
    for r in cells:
        print("q=%2d d=%d |G|=%2d  1-smooth %5d/%d = %.4f   complete %5d/%d = %.4f  brute=%s"
              % (r["q"], r["d"], r["good_roots"], r["one_smooth_count"], r["q"] ** r["d"],
                 r["one_smooth_fraction"], r["complete_split_count"], r["q"] ** r["d"],
                 r["complete_split_fraction"], r["brute_force_matches"]))
    print("--- asymptotic d=3 (formula, no brute force)")
    for r in asym:
        print("q=%7d |G|/q=%.6f  1-smooth=%.8f  limit=%.8f"
              % (r["q"], r["good_fraction"], r["one_smooth_fraction"], r["limit"]))
