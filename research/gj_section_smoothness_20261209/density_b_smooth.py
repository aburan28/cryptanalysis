#!/usr/bin/env python3
"""Exact B-smooth density of the canonical generalized-Jacobian section.

E/F_q : y^2 = x^3 - x, q prime, t = x/y, d = m-1.  The canonical
representative of a kernel element u is

    D = P + Z - T1 - T2 + div(U_u),   U_u = P_u(t) = 1 + u_1 t + ... + u_d t^d.

The zero divisor is t^* div(P_u).  For an irreducible factor g of P_u of degree
e, the fiber over a root of g contributes a closed point of degree e when
1 + 4 t^4 is a square modulo g, and degree 2e otherwise.

Hence the representative is B-smooth iff every irreducible factor g of P_u has
fiber degree at most B.  Writing

    F_B = { monic irreducible g != t : fiber_degree(g) <= B },

the number of B-smooth units is the coefficient sum

    N_B(d,q) = sum_{k=0}^d [z^k] prod_{g in F_B} (1 - z^{deg g})^{-1},

because P_u has constant term 1 and is obtained from a monic polynomial Q (not
divisible by t) by scaling Q to constant term 1.

This script computes N_B by that product and checks it against brute-force
factorization of every unit, for several primes and B = 1,2,3.
"""

from itertools import product
from math import comb

PRIMES = [5, 7, 11, 13, 17]


# --------------------------------------------------------------------------
# polynomial arithmetic over F_q
# --------------------------------------------------------------------------
def trim(a, q):
    a = [x % q for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def mul(a, b, q):
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                out[i + j] = (out[i + j] + ai * bj) % q
    return trim(out, q)


def divmod_poly(a, b, q):
    a = trim(a, q)
    b = trim(b, q)
    inv = pow(b[-1], q - 2, q)
    quo = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        f = a[-1] * inv % q
        shift = len(a) - len(b)
        quo[shift] = f
        for i in range(len(b)):
            a[i + shift] = (a[i + shift] - f * b[i]) % q
        a = trim(a, q)
    return trim(quo, q), a


def mod_poly(a, m, q):
    return divmod_poly(a, m, q)[1]


def powmod(a, e, m, q):
    r = [1]
    a = mod_poly(a, m, q)
    while e:
        if e & 1:
            r = mod_poly(mul(r, a, q), m, q)
        a = mod_poly(mul(a, a, q), m, q)
        e >>= 1
    return r


def eval_poly(a, x, q):
    r = 0
    for c in reversed(a):
        r = (r * x + c) % q
    return r


def monic_irreducibles(q, maxdeg):
    """All monic irreducible polynomials of degree 1..maxdeg, excluding t."""
    out = []
    for deg in range(1, maxdeg + 1):
        for coeffs in product(range(q), repeat=deg):
            g = list(coeffs) + [1]
            if deg == 1:
                if coeffs[0] == 0:
                    continue  # g = t
                out.append(g)
                continue
            # degree 2 or 3: irreducible iff no root in F_q
            if any(eval_poly(g, x, q) == 0 for x in range(q)):
                continue
            out.append(g)
    return out


def fiber_degree(g, q):
    e = len(g) - 1
    h = [1, 0, 0, 0, 4 % q]  # 1 + 4 t^4
    if e == 1:
        tau = (-g[0]) % q  # g = t - tau
        a = (1 + 4 * pow(tau, 4, q)) % q
        split = a == 0 or pow(a, (q - 1) // 2, q) == 1
    else:
        r = powmod(h, (q ** e - 1) // 2, g, q)
        split = (len(r) == 1 and r[0] in (0, 1))
    return e if split else 2 * e


def formula_count(q, d, B):
    dp = [0] * (d + 1)
    dp[0] = 1
    for g in monic_irreducibles(q, d):
        if fiber_degree(g, q) <= B:
            e = len(g) - 1
            for k in range(e, d + 1):
                dp[k] += dp[k - e]
    return sum(dp)


def factor_irreducibles(P, q):
    """(g, multiplicity) for P of degree <= 3, over F_q."""
    P = trim(P, q)
    out = []
    for tau in range(q):
        if eval_poly(P, tau, q) != 0:
            continue
        g = [(-tau) % q, 1]
        mu = 0
        while True:
            quo, rem = divmod_poly(P, g, q)
            if not (len(rem) == 1 and rem[0] == 0):
                break
            P = quo
            mu += 1
        if mu:
            out.append((g, mu))
    if len(P) > 1:
        out.append((P, 1))
    return out


def brute_count(q, d, B):
    n = 0
    for tail in product(range(q), repeat=d):
        P = [1] + list(tail)
        if all(fiber_degree(g, q) <= B for g, _ in factor_irreducibles(P, q)):
            n += 1
    return n


def run():
    rows = []
    for q in PRIMES:
        for d in (1, 2, 3):
            for B in (1, 2, 3):
                f = formula_count(q, d, B)
                b = brute_count(q, d, B)
                rows.append({
                    "q": q, "d": d, "B": B,
                    "formula_count": f,
                    "brute_count": b,
                    "matches": f == b,
                    "fraction": f / (q ** d),
                })
    return rows


if __name__ == "__main__":
    import json
    import sys
    rows = run()
    out = sys.argv[1] if len(sys.argv) > 1 else "density_b_results.json"
    with open(out, "w") as fh:
        json.dump(rows, fh, indent=2, sort_keys=True)
        fh.write("\n")
    bad = [r for r in rows if not r["matches"]]
    print("cells", len(rows), "mismatches", len(bad))
    for q in PRIMES:
        line = []
        for B in (1, 2, 3):
            r = next(x for x in rows if x["q"] == q and x["d"] == 3 and x["B"] == B)
            line.append("B=%d %.4f" % (B, r["fraction"]))
        print("q=%2d d=3: %s" % (q, "  ".join(line)))
