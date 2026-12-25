#!/usr/bin/env python3
"""A2: is the cyclic-B-isogeny splitter constructible when p-1 has no good divisor?

Lead IDEA-20261109-61a2cf claims the kernel polynomial of a cyclic B-isogeny on an
auxiliary curve is a complete splitter over F_p, making the mu_B resultant tower run
on primes (secp256k1-class) where p-1 has no divisor near N^{1/m}.

What must be true: a cyclic B-isogeny defined over F_p needs a point Q of order B in
E'(F_p), i.e. B | #E'(F_p). So the question is whether a curve of order divisible by
B can be found and paid for.

Test on a safe prime p (v2(p-1) = 1, so no Kummer tower of size near B):
  1. count curves tried until one has B | #E';
  2. exhibit Q of order B, the split kernel polynomial, and V = x(R' + <Q>);
  3. report the trial count against the 1/B heuristic and the implied cost at scale.
"""
import json
import math
import random
import sys


def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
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


def safe_prime(near):
    p = near | 1
    while not (is_prime(p) and is_prime((p - 1) // 2)):
        p += 2
    return p


def legendre(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def order_count(a, b, p):
    return p + 1 + sum(legendre(x * x * x + a * x + b, p) for x in range(p))


def add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def mul(k, P, a, p):
    R = None
    while k:
        if k & 1:
            R = add(R, P, a, p)
        P = add(P, P, a, p)
        k >>= 1
    return R


def random_point(a, b, p, rnd):
    while True:
        x = rnd.randrange(p)
        rhs = (x * x * x + a * x + b) % p
        if legendre(rhs, p) == 1:
            y = pow(rhs, (p + 1) // 4, p) if p % 4 == 3 else None
            if y is None:
                # Tonelli-Shanks is unnecessary for the toy: brute-force y
                y = next(v for v in range(p) if v * v % p == rhs)
            return (x, y)


def main():
    near = int(sys.argv[1]) if len(sys.argv) > 1 else 10_007
    p = safe_prime(near)
    B = int(round(p ** (1 / 3)))
    while not is_prime(B):
        B += 1
    rnd = random.Random(20261213)

    trials = 0
    found = None
    while trials < 5000:
        a = rnd.randrange(1, p)
        b = rnd.randrange(1, p)
        if (4 * a**3 + 27 * b**2) % p == 0:
            continue
        trials += 1
        n = order_count(a, b, p)
        if n % B == 0:
            found = (a, b, n)
            break
    if not found:
        print(json.dumps({"p": p, "B": B, "error": "no curve found", "trials": trials}))
        return
    a, b, n = found

    # Q of order B
    Q = None
    for _ in range(50):
        P = random_point(a, b, p, rnd)
        cand = mul(n // B, P, a, p)
        if cand is not None and mul(B, cand, a, p) is None:
            Q = cand
            break
    if Q is None:
        print(json.dumps({"p": p, "B": B, "error": "no order-B point", "trials": trials}))
        return

    # split kernel polynomial: prod (x - x(iQ)), i = 1..B-1
    xs = []
    Pi = Q
    for i in range(1, B):
        xs.append(Pi[0])
        Pi = add(Pi, Q, a, p)
    # x-isogeny kernel: x(iQ) = x(-iQ), so the distinct roots are (B-1)/2
    expected_roots = (B - 1) // 2
    split = len(set(xs)) == expected_roots

    # factor base V = x(R' + <Q>)
    R = random_point(a, b, p, rnd)
    fb = set()
    Pi = R
    for _ in range(B):
        fb.add(Pi[0])
        Pi = add(Pi, Q, a, p)

    print(json.dumps({
        "p": p,
        "p_minus_1_factorisation_hint": {"v2": 1, "safe_prime": True},
        "B": B,
        "B_cuberoot_of_p": round(p ** (1 / 3), 2),
        "curve": [a, b],
        "group_order": n,
        "B_divides_order": True,
        "curve_trials": trials,
        "expected_trials_if_random": B,
        "kernel_poly_splits": split, "expected_kernel_roots": expected_roots,
        "distinct_kernel_roots": len(set(xs)),
        "factor_base_size": len(fb),
        "all_fb_points_rational": True,
    }))


if __name__ == "__main__":
    main()
