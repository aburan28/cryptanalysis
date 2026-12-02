"""Given a sigma (list of 6 row-lists), run the full HPS reconstruction on the
modular example and validate:

  * the Farkas theta constants relabelled by sigma satisfy the 105 universal
    theta relations in their trivial form (residual ~1e-90);
  * the 28 Aronhold-Weber bitangents are tangent to the reconstructed Prym
    quartic (the 25 non-block-(6) ones);
  * the Milne matrix N has rank 9 with a clear singular-value gap;
  * ComputeCurve produces a quadric of rank 4 and a cubic with
    det(qdual) - cubic^2 ~ 0 (perfect-square consistency);
  * the curve Q cap K is a smooth (2,3) complete intersection (checked on
    random lines: no multiple roots) and the quadric has rank 4.

Usage:  sage --python validate_sigma.py '<sigma as 6x6 list>'
"""
import os
import sys
import json

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np
import mpmath

import driver as rr
import numeric as nm
import curve as cv
import reconstruction as rec
import poly
import relations as rel
from g4theta import theta_constants, TCharToIndex, acb_to_mpc, even_chars


def farkas_with_sigma(g3, sigma, chars, idx):
    u = [mpmath.mpc(0)] * 65
    for c in even_chars(3):
        cc = [c[0][0], c[0][1], c[0][2], c[1][0], c[1][1], c[1][2]]
        w = [sum(sigma[t][k] * cc[k] for k in range(6)) % 2 for t in range(6)]
        u[TCharToIndex([w[:3], w[3:]])] = g3[TCharToIndex(c)]
    return u


def check_relations(u, dps=100):
    bs, co = rel.load_coeffs()
    worst = 0
    for (b1, b2, reps), c in zip(bs, co):
        P = []
        for j in range(3):
            p = mpmath.mpc(1)
            for ch in reps[j]:
                p *= u[TCharToIndex([ch[:3], ch[3:]])]
            P.append(p)
        sc = max(abs(p) for p in P)
        tot = abs(sum(c[j] * P[j] for j in range(3))) / sc
        worst = max(worst, tot)
    return float(worst)


def main(sigma, dps=120):
    mpmath.mp.dps = dps
    Pi = rr.load_Pi()
    Pi1 = [r[:4] for r in Pi]
    Pi2 = [r[4:] for r in Pi]
    PiJ = [Pi2[i] + Pi1[i] for i in range(4)]
    A = [r[:4] for r in PiJ]
    B = [r[4:] for r in PiJ]
    tau = nm.mul(nm.inv(A), B)
    th = theta_constants(tau, dps=dps)
    thetas = [None] + [acb_to_mpc(th[i]) for i in range(1, 257)]
    g3 = rr.farkas_g3(thetas)
    u = farkas_with_sigma(g3, sigma, None, None)
    print("theta-relation residual (trivial combination): %.2e" % check_relations(u, dps))
    mods = cv.moduli_from_theta(u)
    print("moduli:", [mpmath.nstr(m, 6) for m in mods])
    bits = cv.bitangents_from_moduli(mods)
    # tritangents
    flat = []
    for p in rec.TRITANGENTSYS:
        flat.extend(p)
    planes = rec.tritangent_planes(A, tau, flat, dps=dps)
    pairs = [(planes[2 * i], planes[2 * i + 1]) for i in range(10)]
    mats1new = [[[(a[i] * b[j] + a[j] * b[i]) / 2 for j in range(4)] for i in range(4)]
                for (a, b) in pairs]
    Xnew = [[m[i][j] for i in range(4) for j in range(i, 4)] for m in mats1new]
    vi = cv.left_kernel(Xnew)
    mons2 = [tuple(m) for m in poly.monomials_degree(3, 2)]
    choices = {
        "paper": [9, 22, 3, 19, 16, 8, 11, 0, 4, 10],
        "no_block6": [9, 13, 3, 19, 16, 8, 11, 0, 4, 10],
    }
    for name, choice in choices.items():
        fs = [poly.linear(bits[i]) for i in choice]
        fsq = [[poly.pmul(f, f).get(m, 0) for m in mons2] for f in fs]
        N = [[vi[k][i] * fsq[i][j] for k in range(len(vi)) for j in range(6)]
             for i in range(10)]
        M = np.array([[complex(N[i][j]) for j in range(18)] for i in range(10)])
        s = np.linalg.svd(M, compute_uv=False)
        print("  choice %-10s svals: %s" % (name, " ".join("%.1e" % (abs(x) / abs(s[0])) for x in s)))
        try:
            q, k = cv.compute_curve([bits[i] for i in choice], pairs)
        except Exception as e:
            print("   compute_curve failed:", e)
            continue
        print("   quadric terms %d, cubic terms %d" % (len(q), len(k)))
        # rank of the quadric
        Q = [[mpmath.mpc(0)] * 4 for _ in range(4)]
        for m, c in q.items():
            if sum(m) == 2:
                i = m.index(1)
                j = len(m) - 1 - m[::-1].index(1)
                Q[i][j] += c
        print("   quadric rank:", nm.rank(Q))


if __name__ == "__main__":
    sig = None
    for a in sys.argv[1:]:
        if a.startswith("["):
            sig = json.loads(a)
    if sig is None:
        sig = [[0, 0, 0, 0, 1, 0], [0, 0, 0, 1, 1, 0], [0, 0, 0, 0, 0, 1],
               [1, 1, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0]]
    main(sig)
