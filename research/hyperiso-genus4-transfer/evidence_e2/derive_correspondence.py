"""Derive the Richelot quadratics from first principles.

The Richelot correspondence between C: y^2=f1f2f3 and C': y'^2=g1g2g3 is classically
  f_i(x) g_j(x') + f_j(x) g_i(x') = 0 ,   y y' = c * f_i(x) g_j(x') (x - x')
for a pairing (i,j | k) with {i,j,k}={1,2,3}.  Squaring the second equation and using
the first gives the consistency identity
  (x - x')^2 + f_k(x) g_k(x') * s  -  lambda (f_i g_j + f_j g_i) == 0        (*)
(for constants s, lambda).  We solve the linear system (*) for the g's (9 unknowns
+ lambda + s), for each pairing, and check which solution exists / is classical.
Then the codomain is y'^2 = g1 g2 g3 up to a constant, determined by point counts.
"""
import random, sys, itertools
sys.path.insert(0, '.')
from richlib import *

def bivariate_coeffs(K, fi, gj):
    """coeffs of f_i(x) g_j(x') in monomials x^p x'^q, p,q<=2 -> dict (p,q)->val"""
    out = {}
    for p in range(3):
        for q in range(3):
            out[(p, q)] = K.mul(fi[p] if p < 3 else K.zero,
                                gj[q] if q < 3 else K.zero)
    return out

def solve_correspondence(K, f1, f2, f3, pairing):
    """pairing = (i, j, k): index triple. Solve (*) for g1,g2,g3 (each (a,b,c)),
    lambda, mu (scale of the f_k g_k term) as a LINEAR system via brute-force
    nullspace over the prime field.
    Monomial basis: x^p x'^q, p,q in 0..2 (9 equations). Unknowns: 9 g-coeffs
    + lam + mu = 11.  Also include the pure (x-x')^2 terms as constants.
    """
    q = K.q
    i, j, k = pairing
    fs = [f1, f2, f3]
    # unknown vector: [g1a,g1b,g1c, g2a,g2b,g2c, g3a,g3b,g3c, lam, mu]
    NU = 11
    rows = []
    for p in range(3):
        for qq in range(3):
            row = [0] * NU
            # constant part: (x-x')^2 -> x^2: +1 ; x'^2: +1 ; x x': -2
            const = 0
            if (p, qq) == (2, 0): const += 1
            if (p, qq) == (0, 2): const += 1
            if (p, qq) == (1, 1): const -= 2
            # mu * f_k(x) g_k(x')
            fk = fs[k]; gkbase = 3 * k
            for dp in range(3):
                for dq in range(3):
                    if p - dp >= 0 and qq - dq >= 0 and (p - dp) + (qq - dq) <= 2:
                        pass
            # coefficient of x^p x'^q in f_k(x) g_k(x') = sum_{dp+dq} fk[dp]*gk[dq]
            for dp in range(3):
                for dq in range(3):
                    if dp + dq == p and True:
                        pass
            # simpler: coefficient of x^p x'^q in f(x)g(x') is fk[p]*gk[qq]
            row[gkbase + 0 + 0] = row[gkbase + 0 + 0]  # placeholder
            # mu term: mu * fk[p] * gk[qq]
            coef_mu = fk[p] if p < len(fk) else 0
            # gk[qq] is unknown index gkbase+qq -> handled in lam part below
            # lam * (f_i(x) g_j(x') + f_j(x) g_i(x'))
            fi_, fj_ = fs[i], fs[j]
            gjbase, gibase = 3 * j, 3 * i
            # lam * ( fi[p]*gj[qq] + fj[p]*gi[qq] )
            # We build rows as linear forms; store as (const, coeffs over unknowns)
            rows.append((p, qq, const, coef_mu, fi_, gjbase, fj_, gibase))
    # Build the actual linear system: unknowns u[0..10]
    # equations: const + mu*fk[p]*gk[qq] - lam*(fi[p]*gj[qq]+fj[p]*gi[qq]) = 0
    # note mu and lam are unknowns u[9], u[10]
    A = []   # each equation: list of 12 coefficients (11 unknowns + const), = 0
    for (p, qq, const, coef_mu, fi_, gjbase, fj_, gibase) in rows:
        pass
    return None

if __name__ == '__main__':
    print("placeholder - replaced below")
