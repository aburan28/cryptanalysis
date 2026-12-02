"""Sign fixing for the genus-3 theta constants obtained from Farkas' lemma
(products of genus-4 theta constants, square roots taken with an arbitrary
branch).

Riemann's quartic relations: for every 2-dimensional totally singular subspace
<b1,b2> (a "block") and each of its three cosets, the products
    P_j = prod_{c in coset_j} theta_c
satisfy   sum_j c_j P_j = 0
with the coefficients c_j = +-1 given by the theta transformation formula
(the "carry" computation of magma/signs.m).  This determines the signs of the
theta constants up to sign changes by a quadratic refinement of the Weil
pairing; those leave the moduli ratios of ModuliFromTheta invariant (this is
checked in validate_g3_signs.sage).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath
import gf2
from g4theta import even_chars, TCharToIndex


def Jmat(n=3, upper_only=False):
    Z = gf2.zeros(n, n)
    I = gf2.identity(n)
    if upper_only:
        return gf2.block_matrix([[Z, I], [Z, Z]])
    return gf2.block_matrix([[Z, I], [I, Z]])


def bil(a, b, M):
    return sum(a[i] * M[i][j] * b[j] for i in range(len(a)) for j in range(len(a)))


def pos1(v):
    for i, x in enumerate(v):
        if x == 1:
            return i + 1
    return 0


def _chars():
    return sorted(even_chars(3), key=lambda c: tuple(list(c[0]) + list(c[1])))


def blocks():
    """Blocks <b1,b2> with 3 cosets of 4 even characteristics and carry
    coefficients +-4."""
    Jm = Jmat(3)
    J1 = Jmat(3, True)
    W = [[(k >> (5 - i)) & 1 for i in range(6)] for k in range(64)]
    chars = _chars()
    out = []
    for b1 in W:
        for b2 in W:
            if sum(b1) == 0 or sum(b2) == 0:
                continue
            if bil(b1, b2, Jm) % 2 != 0:
                continue
            p1, p2 = pos1(b1), pos1(b2)
            if not (p1 < p2):
                continue
            if b1[p2 - 1] != 0:
                continue
            if bil(b1, b1, J1) != 0 or bil(b2, b2, J1) != 0:
                continue
            lst = []
            for cha in chars:
                ve = list(cha[0]) + list(cha[1])
                if bil(b1, ve, Jm) == 0 and bil(b2, ve, Jm) == 0:
                    lst.append(ve)
            rep = [v for v in lst if v[p1 - 1] == 0 and v[p2 - 1] == 0]
            if len(rep) != 3:
                continue
            cosets = []
            for r in rep:
                cosets.append([r,
                               [(r[k] + b1[k]) % 2 for k in range(6)],
                               [(r[k] + b2[k]) % 2 for k in range(6)],
                               [(r[k] + b1[k] + b2[k]) % 2 for k in range(6)]])
            b = [[0] * 6, b1, b2, [(b1[k] + b2[k]) % 2 for k in range(6)]]
            coeff = []
            for j in range(3):
                s = 0
                for mu in range(4):
                    exp = 0
                    for xi in range(4):
                        v = [cosets[j][xi][k] - b[mu][k] for k in range(6)]
                        car = [x // 2 for x in v]
                        exp += sum(v[k] * J1[k][l] * car[l] for k in range(6) for l in range(6))
                    s += (-1) ** exp
                coeff.append(s)
            if all(x == 0 for x in rep[0]):
                coeff[0] -= 8
            out.append((b1, b2, rep, cosets, coeff))
    out = [o for o in out if all(abs(c) == 4 for c in o[4])]
    return out


def sign_equations(thetas, bs=None, verbose=False):
    """Return rows/rhs of the GF(2) system for the sign bits x_c.

    thetas: dict (6-tuple char) -> complex value (arbitrary branch)."""
    if bs is None:
        bs = blocks()
    index = {tuple(list(c[0]) + list(c[1])): i for i, c in enumerate(_chars())}
    rows, rhs, used = [], [], 0
    for (b1, b2, rep, cosets, coeff) in bs:
        c = [q // 4 for q in coeff]
        P = []
        for j in range(3):
            v = mpmath.mpc(1)
            for xi in range(4):
                v *= thetas[tuple(cosets[j][xi])]
            P.append(v)
        best = None
        for s1 in (1, -1):
            for s2 in (1, -1):
                s = [1, s1, s2]
                tot = sum(c[j] * s[j] * P[j] for j in range(3))
                if best is None or abs(tot) < best[0]:
                    best = (abs(tot), s)
        scale = max(abs(p) for p in P)
        if best[0] > 1e-18 * scale:
            if verbose:
                print("block skipped, residual %.3e" % float(best[0] / scale))
            continue
        used += 1
        s = best[1]
        for j in (1, 2):
            row = [0] * 36
            for xi in range(4):
                row[index[tuple(cosets[j][xi])]] ^= 1
                row[index[tuple(cosets[0][xi])]] ^= 1
            rows.append(row)
            rhs.append(0 if s[j] == 1 else 1)
    return rows, rhs, used


def apply_signs(thetas, sol):
    """Flip thetas according to the GF(2) solution vector."""
    chars = _chars()
    out = dict(thetas)
    for i, c in enumerate(chars):
        key = tuple(list(c[0]) + list(c[1]))
        if sol[i]:
            out[key] = -out[key]
    return out


def solve(thetas, verbose=False):
    rows, rhs, used = sign_equations(thetas, verbose=verbose)
    sol = gf2.solve(rows, rhs)
    return sol, rows, used
