#!/usr/bin/env python3
"""B5 search: curves whose 6-step Velu chain has a fully F_p-rational kernel.

The |V| = 2^k matched comparison needs ker(phi_k) ∩ E(F_p) to have order 2^k,
i.e. every 2-isogeny fibre in the chain splits over F_p. `2^k | #E` is not
sufficient (LEAD-B5-RESULT.md step 3).

Curve family: y^2 = x^3 + a x + b with a rational root x0, so (x0,0) is a
rational 2-torsion point; in shifted coordinates X = x - x0 the curve is
y^2 = X^3 + A X^2 + B X with A = 3 x0, B = 3 x0^2 + a, and the chain is
    x' = x + B_j/x + A_j,   A_{j+1} = -2 A_j,  B_{j+1} = A_j^2 - 4 B_j.

A point P is in ker(phi_6) iff some intermediate image has x-coordinate 0.
We count rational kernel points by scanning all x in F_p.
"""
import json
import sys

import numpy as np


def is_prime(n):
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


p = int(sys.argv[1]) if len(sys.argv) > 1 else 131_713
assert is_prime(p), "p must be prime (131137 = 71*1847 is composite)"
assert (p - 1) % 64 == 0, "need 2^6 | p-1"
assert p % 4 == 1 or True
x0_max = int(sys.argv[2]) if len(sys.argv) > 2 else 6
a_max = int(sys.argv[3]) if len(sys.argv) > 3 else 20000

xs = np.arange(p, dtype=np.int64)
sq = (xs * xs) % p
qr = np.zeros(p, dtype=bool)
qr[sq] = True


def leg_arr(f):
    """Legendre symbol array; f is int64 mod p."""
    f = f % p
    out = np.zeros(f.shape, dtype=np.int64)
    nz = f != 0
    out[nz] = np.where(qr[f[nz]], 1, -1)
    return out


def mod_inv(a):
    """Inverse mod p by binary exponentiation (a^(p-2)); a nonzero."""
    e = p - 2
    r = np.ones_like(a)
    b = a % p
    while e:
        if e & 1:
            r = (r * b) % p
        b = (b * b) % p
        e >>= 1
    return r


def count_points(a, b):
    f = (xs**3 + a * xs + b) % p
    return p + 1 + int(leg_arr(f).sum())


def rational_kernel_x(A0, B0):
    """Count x in F_p whose shifted orbit hits 0 within 6 chain steps."""
    A, B = A0, B0
    cx = (xs - x0) % p if False else None
    return None


def kernel_count(A0, B0, x0v):
    cx = (xs - x0v) % p
    hit = np.zeros(p, dtype=bool)
    A, B = A0, B0
    for _ in range(6):
        z = (cx == 0)
        hit |= z
        safe = np.where(z, 1, cx)
        cx = (cx + (B * mod_inv(safe) + A)) % p
        A, B = (-2 * A) % p, (A * A - 4 * B) % p
    z = (cx == 0)
    hit |= z
    return int(hit.sum())


results = []
for x0 in range(1, x0_max + 1):
    for a in range(1, a_max + 1):
        b = (-(x0**3 + a * x0)) % p
        n = count_points(a, b)
        if n % 64:
            continue
        A0 = (3 * x0) % p
        B0 = (3 * x0 * x0 + a) % p
        kc = kernel_count(A0, B0, x0)
        if kc >= 32:
            results.append({"x0": x0, "a": a, "b": int(b), "E": n, "kernel_x": kc})
            print(json.dumps(results[-1]), flush=True)

print(json.dumps({"p": p, "candidates": x0_max * a_max, "found": len(results)}))
