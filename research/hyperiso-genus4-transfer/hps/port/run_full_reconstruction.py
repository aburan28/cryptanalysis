"""Full HPS reconstruction on the modular example (300-digit period matrix).

Pipeline:
  big period matrix -> tau -> 256 theta constants (FLINT)
  -> Farkas genus-3 theta constants -> nine Weber moduli
  -> 28 Aronhold-Weber bitangents, with the alpha_67 bitangent (index 22)
     supplied numerically (data/alpha67_bitangent.json; the closed formula of
     Dolgachev's Thm 6.1.9 for that family is still missing in this port)
  -> ten tritangent planes from theta derivatives
  -> ComputeCurve -> quadric + cubic.

Validation (printed):
  * Milne singular values of N: rank 9 with a ~1e-118 gap;
  * rank of the quadric = 4;
  * all 20 tritangent planes are tangent (restriction of the cubic to the
    conic Q cap H is a perfect square of a binary cubic).

Usage:  sage --python run_full_reconstruction.py
"""
import os
import sys
import json

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath
import numpy as np

import driver as rr
import curve as cv
import reconstruction as rec
import numeric as nm
import poly
from g4theta import theta_constants, TCharToIndex, acb_to_mpc, even_chars

DPS = 300


def load_alpha67():
    d = json.load(open(os.path.join(HERE, "..", "data", "alpha67_bitangent.json")))
    return [mpmath.mpc(d[0][0], d[0][1]), mpmath.mpc(d[1][0], d[1][1]), mpmath.mpc(1)]


def conic_param(Q, h):
    basis = nm.kernel([h])
    u, v, w = basis

    def qf(x, y):
        return sum(x[i] * Q[i][j] * y[j] for i in range(4) for j in range(4))

    c0, c1, c2 = qf(u, u), 2 * qf(u, v), qf(v, v)
    s = (-c1 + mpmath.sqrt(c1 * c1 - 4 * c0 * c2)) / (2 * c2)
    P = [u[k] + s * v[k] for k in range(4)]
    qu, quv, qv = qf(u, u), qf(u, v), qf(v, v)
    BPu, BPv = qf(P, u), qf(P, v)
    Amat = [[0] * 3 for _ in range(4)]
    for k in range(4):
        Amat[k][0] = P[k] * qu - 2 * BPu * u[k]
        Amat[k][1] = P[k] * 2 * quv - 2 * (BPu * v[k] + BPv * u[k])
        Amat[k][2] = P[k] * qv - 2 * BPv * v[k]
    return Amat


def restrict_poly(F, Amat):
    out = {}
    for m, c in F.items():
        p = {(0, 0): mpmath.mpc(1)}
        for idx in range(3):
            for _ in range(m[idx]):
                np2 = {}
                for (a1, b1), cf in p.items():
                    for (a2, b2), cf2 in [((2, 0), Amat[idx][0]), ((1, 1), Amat[idx][1]),
                                          ((0, 2), Amat[idx][2])]:
                        key = (a1 + a2, b1 + b2)
                        np2[key] = np2.get(key, mpmath.mpc(0)) + cf * cf2
                p = np2
        for k2, cf in p.items():
            out[k2] = out.get(k2, mpmath.mpc(0)) + c * cf
    return out


def is_square(bin6):
    cs = [bin6.get((6 - i, i), mpmath.mpc(0)) for i in range(7)]
    sc = max(abs(x) for x in cs)
    if abs(cs[0]) < 1e-20 * sc or abs(cs[6]) < 1e-20 * sc:
        return None
    best = None
    for sa in (1, -1):
        a = sa * mpmath.sqrt(cs[0])
        for sd in (1, -1):
            d = sd * mpmath.sqrt(cs[6])
            b = cs[1] / (2 * a)
            c2 = cs[5] / (2 * d)
            res = (abs(cs[2] - (b * b + 2 * a * c2)) + abs(cs[3] - 2 * (a * d + b * c2))
                   + abs(cs[4] - (c2 * c2 + 2 * b * d))) / sc
            if best is None or res < best:
                best = res
    return best


def main():
    mpmath.mp.dps = DPS
    Pi = rr.load_Pi()
    Pi1 = [r[:4] for r in Pi]
    Pi2 = [r[4:] for r in Pi]
    PiJ = [Pi2[i] + Pi1[i] for i in range(4)]
    A = [r[:4] for r in PiJ]
    B = [r[4:] for r in PiJ]
    tau = nm.mul(nm.inv(A), B)
    th = theta_constants(tau, dps=DPS)
    thetas = [None] + [acb_to_mpc(th[i]) for i in range(1, 257)]
    g3 = rr.farkas_g3(thetas)
    mods = cv.moduli_from_theta(g3)
    bits = cv.bitangents_from_moduli(mods)
    bits[22] = load_alpha67()
    flat = []
    for p in rec.TRITANGENTSYS:
        flat.extend(p)
    planes = rec.tritangent_planes(A, tau, flat, dps=DPS)
    pairs = [(planes[2 * i], planes[2 * i + 1]) for i in range(10)]
    choice = [9, 22, 3, 19, 16, 8, 11, 0, 4, 10]

    mons2 = [tuple(m) for m in poly.monomials_degree(3, 2)]
    mats = [[[(a[i] * b[j] + a[j] * b[i]) / 2 for j in range(4)] for i in range(4)]
            for (a, b) in pairs]
    Xnew = [[m[i][j] for i in range(4) for j in range(i, 4)] for m in mats]
    vi = cv.left_kernel(Xnew)
    fs = [poly.linear(bits[i]) for i in choice]
    fsq = [[poly.pmul(f, f).get(m, 0) for m in mons2] for f in fs]
    N = [[vi[k][i] * fsq[i][j] for k in range(len(vi)) for j in range(6)] for i in range(10)]
    U, S, V = mpmath.svd(mpmath.matrix(N))
    sv = [S[i, 0] for i in range(S.rows)]
    print("Milne singular values (normalised):",
          " ".join("%.2e" % float(sv[i] / sv[0]) for i in range(len(sv))))

    q, k = cv.compute_curve([bits[i] for i in choice], pairs)
    Q = [[mpmath.mpc(0)] * 4 for _ in range(4)]
    for m, c in q.items():
        nz = [i for i in range(4) if m[i]]
        if len(nz) == 2 and m[nz[0]] == 1:
            Q[nz[0]][nz[1]] += c / 2
            Q[nz[1]][nz[0]] += c / 2
        elif len(nz) == 1:
            Q[nz[0]][nz[0]] += c
    print("quadric: %d terms, rank %d, det %s"
          % (len(q), nm.rank(Q), mpmath.nstr(mpmath.det(mpmath.matrix(Q)), 6)))
    print("cubic: %d terms" % len(k))
    ok = 0
    for (H, Hp) in pairs:
        for h in (H, Hp):
            r = is_square(restrict_poly(k, conic_param(Q, h)))
            if r is not None and r < 1e-15:
                ok += 1
    print("tritangent planes that are tangent to the curve:", ok, "/ 20")
    return q, k


if __name__ == "__main__":
    if "--dps" in sys.argv:
        DPS = int(sys.argv[sys.argv.index("--dps") + 1])
    main()
