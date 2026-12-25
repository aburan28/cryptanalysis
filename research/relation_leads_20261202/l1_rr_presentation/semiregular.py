#!/usr/bin/env python3
"""Semi-regular yardstick for the four PKM presentations (raw, sym, rr, rrsub).

For n variables and equation degrees d_i, the semi-regular degree of
regularity is the index of the first non-positive coefficient of
prod_i (1 - z^{d_i}) / (1 - z)^n (Bardet-Faugere-Salvy), and the Macaulay
width there is C(n + D, D). The tower systems are NOT semi-regular (their
measured solving degrees are far lower), so this is a yardstick for how the
presentations' shapes compare, not a prediction of max_cols.
Shapes (per pkm_tower_pilot.rs):
  raw:   n = m t + m - 2;  (m - 1) S3 of degree 4, m t tower quadrics
  sym:   n = m t;          S~_{m+1} of degree 2^{m-1}, m t Graeffe quadrics
  rr:    n = m t + m - 1;  m parametrisation quadrics, m t Graeffe quadrics
  rrsub: n = m t - 1;      m first-level equations of degree 4, m (t - 1) quadrics
"""
from math import comb, log10


def dreg(n, degs, cap=200):
    # power series coefficients of prod(1 - z^d) / (1 - z)^n up to cap
    poly = [1] + [0] * cap
    for d in degs:
        for k in range(cap, d - 1, -1):
            poly[k] -= poly[k - d]
    for _ in range(n):
        for k in range(1, cap + 1):
            poly[k] += poly[k - 1]
    for k, c in enumerate(poly):
        if c <= 0:
            return k
    return None


def shapes(m, t):
    return {
        "raw": (m * t + m - 2, [4] * (m - 1) + [2] * (m * t)),
        "sym": (m * t, [2 ** (m - 1)] + [2] * (m * t)),
        "rr": (m * t + m - 1, [2] * (m + m * t)),
        "rrsub": (m * t - 1, [4] * m + [2] * (m * (t - 1))),
    }


print("| m | t | N | " + " | ".join(f"{k}: n, D_reg, log10 width" for k in ("raw", "sym", "rr", "rrsub")) + " |")
print("|--:|--:|--:|" + "---|" * 4)
for m in range(2, 10):
    t0 = max(1, (m - 1).bit_length())
    for t in range(t0, min(t0 + 4, 9)):
        row = []
        for k, (n, degs) in shapes(m, t).items():
            D = dreg(n, degs)
            w = comb(n + D, D) if D is not None else None
            row.append(f"{n}, {D}, {log10(w):.1f}" if w else f"{n}, -, -")
        print(f"| {m} | {t} | {m*t} | " + " | ".join(row) + " |")
