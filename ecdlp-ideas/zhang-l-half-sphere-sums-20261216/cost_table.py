#!/usr/bin/env python3
"""Headline cost of Zhang's L_q[1/2, sqrt12] sphere-sum ECDLP algorithm
(preprint of 16 Dec 2026) against matched Pollard rho, from the paper's own
formulas. Documentation arithmetic only: not an experiment, not evidence.

  n = 3 + ceil(log2 q)                                  (paper, Section 1)
  (4.1): a = ceil(sqrt n), d = floor(sqrt(12 n / ceil(log2 n))), g = ceil(a/d),
         A_rad = 2^ceil(n/(2a)), B = A_rad^2 + 1, Y = B^g
  (10.5): T <= D* (Y^10 + Y^6 n^{d/2}), space <= D* Y^2 bits,
          D* = 2^{O(sqrt n)} with an unstated constant (set to 1 here).
  Asymptotic form: log2 T ~ sqrt12 * X_n, X_n = sqrt(n log2 n).
Rho: ~ sqrt(pi N / 4) group ops, N ~ q, i.e. about 2^{(bits)/2 - 0.17}.
"""
import math

def row(bits):
    n = 3 + bits
    a = math.ceil(math.sqrt(n))
    d = math.floor(math.sqrt(12 * n / math.ceil(math.log2(n))))
    g = math.ceil(a / d)
    arad = 2 ** math.ceil(n / (2 * a))
    B = arad * arad + 1
    log2Y = g * math.log2(B)
    t1 = 10 * log2Y
    t2 = 6 * log2Y + (d / 2) * math.log2(n)
    Xn = math.sqrt(n * math.log2(n))
    return dict(bits=bits, n=n, a=a, d=d, g=g, log2B=math.log2(B), log2Y=log2Y,
                log2T_integer=max(t1, t2) + math.log2(1 + 2 ** -abs(t1 - t2)),
                log2T_asym=math.sqrt(12) * Xn, log2_space=2 * log2Y,
                log2_rho=bits / 2 - 0.17)

if __name__ == "__main__":
    print("bits    n   a   d  g  log2B  log2Y  log2T(4.1+10.5)  sqrt12*X_n  log2 space(bits)  log2 rho ops")
    for b in (16, 24, 32, 40, 48, 64, 80, 96, 128, 160, 192, 224, 256, 384, 448, 512, 768, 1024):
        r = row(b)
        print(f"{r['bits']:4d} {r['n']:4d} {r['a']:3d} {r['d']:3d} {r['g']:2d} {r['log2B']:6.1f} {r['log2Y']:6.1f} "
              f"{r['log2T_integer']:14.1f} {r['log2T_asym']:11.1f} {r['log2_space']:14.1f} {r['log2_rho']:12.1f}")
    for b in range(100, 4000):
        r = row(b)
        if r['log2T_integer'] < r['log2_rho']:
            print(f"first bit size where the integer-parameter bound (D*=1) is below rho: {b} bits")
            break
    else:
        print("integer-parameter bound (D*=1) never below rho up to 4000 bits")
    for b in range(100, 4000):
        r = row(b)
        if r['log2T_asym'] < r['log2_rho']:
            print(f"first bit size where the asymptotic form sqrt12*X_n is below rho: {b} bits")
            break
