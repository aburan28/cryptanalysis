#!/usr/bin/env python3
"""B5 independent kernel verification (vectorized, independent code path).

For a curve y^2 = x^3 + a x + b with rational 2-torsion root x0 (so b = -(x0^3 + a x0)),
the 6-step Velu chain in shifted coordinates X = x - x0 is

    x' = x + B_j/x + A_j,   A_{j+1} = -2 A_j,  B_{j+1} = A_j^2 - 4 B_j,

with A_0 = 3 x0, B_0 = 3 x0^2 + a. A point P lies in the kernel of the 6-step
composition iff its forward x-orbit hits 0 at some step 0..5 BEFORE a map is
applied (x=0 is the point (0,0), whose image is O, and O stays), plus O itself.

Independence from b5_kernel_search.py:
  * curve membership via a pure-Python set of quadratic residues (the scan uses a
    numpy boolean array);
  * the orbit is iterated vectorized over the curve x-set only (the scan iterates
    all x in F_p, curve or not);
  * no post-6-map final check (the scan's version counts points whose 6th image is
    (0,0), which are NOT in the kernel);
  * no fake continuation after a hit.

kernel_points counts O explicitly and gives each hitting x one point if rhs(x)=0
else two (+-y). The rational kernel of a degree-64 separable composition is a
subgroup of order dividing 64, so kernel_points must be a power of two <= 64.

Usage: python3 b5_verify_kernel.py <p> <x0> <a> [b]
"""
import json
import sys

import numpy as np

p = int(sys.argv[1])
x0 = int(sys.argv[2])
a = int(sys.argv[3])
b = int(sys.argv[4]) if len(sys.argv) > 4 else (-(x0**3 + a * x0)) % p


def _is_prime(n):
    if n < 2:
        return False
    for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % sp == 0:
            return n == sp
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for aa in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(aa, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


assert _is_prime(p), "p must be prime"
assert (p - 1) % 64 == 0, "need 2^6 | p-1 for the |V|=64 comparison"
A0 = (3 * x0) % p
B0 = (3 * x0 * x0 + a) % p

# --- curve membership: pure-Python QR set (independent of the scan's numpy table)
squares = {(i * i) % p for i in range(p)}

# curve x-set: rhs(x) = x^3 + a x + b is a square (0 counts: y=0 point)
xs = np.arange(p, dtype=np.int64)
rhs = (xs**3 + a * xs + b) % p
# vectorized membership: build a lookup boolean from the pure-Python set
in_curve = np.zeros(p, dtype=bool)
for s in squares:
    in_curve[s] = True
curve_x = xs[in_curve[rhs]]

# --- vectorized orbit over the curve x-set
cx = (curve_x - x0) % p
hit = np.zeros(cx.shape, dtype=bool)
A, B = A0, B0
for j in range(6):
    hit |= (cx == 0)
    active = cx != 0
    inv = np.ones(cx.shape, dtype=np.int64)
    # elementwise modular inverse via square-and-multiply (p < 2^17, products < 2^34 fit int64)
    e = p - 2
    acc = np.ones(cx.shape, dtype=np.int64)
    base = cx.copy()
    while e:
        if e & 1:
            acc = (acc * base) % p
        base = (base * base) % p
        e >>= 1
    inv = acc
    nxt = np.where(active, (cx + B * inv + A) % p, cx)
    cx = nxt
    A, B = (-2 * A) % p, (A * A - 4 * B) % p

# points whose unshifted x is x0 have cx == 0 at step 0 -> hit; handled uniformly.
hit_x = curve_x[hit]

# kernel point count: O, plus per hitting x: 1 if rhs(x)=0 else 2
zero_rhs = np.array([(int(x) ** 3 + a * int(x) + b) % p == 0 for x in hit_x])
kernel_points = 1 + int(2 * (~zero_rhs).sum() + zero_rhs.sum())
kernel_x_count = int(len(hit_x))

n_k = kernel_points
pow2 = n_k > 0 and (n_k & (n_k - 1)) == 0

print(json.dumps({
    "p": p, "x0": x0, "a": a, "b": b,
    "curve_x_count": int(len(curve_x)),
    "kernel_points": n_k,
    "kernel_x_count": kernel_x_count,
    "kernel_x_first10": [int(x) for x in hit_x[:10]],
    "kernel_order_pow2_divides_64": bool(pow2 and n_k <= 64),
    "criterion_32_x": kernel_x_count >= 32,
}))