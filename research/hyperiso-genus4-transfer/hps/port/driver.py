"""Driver: big period matrix -> (quadric, cubic) for a non-hyperelliptic genus-4
Jacobian, following HPS.

Usage:  sage run_reconstruct.sage [--dps 200] [--example modular]
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath
import numeric as nm
import curve as cv
import reconstruction as rec
import g3signs
from g4theta import theta_constants, theta_jets, TCharToIndex, even_chars, acb_to_mpc


def load_Pi(fname="modular_Pi.txt"):
    rows = []
    with open(os.path.join(HERE, "..", "data", fname)) as f:
        vals = [line.split() for line in f if line.strip()]
    for k in range(4):
        rows.append([mpmath.mpc(mpmath.mpf(vals[k * 8 + j][0]),
                                mpmath.mpf(vals[k * 8 + j][1])) for j in range(8)])
    return rows


def farkas_g3(thetas):
    """Magma's Farkas lemma step: genus-4 theta constants -> genus-3 squares."""
    g3 = [mpmath.mpc(0)] * 65
    ev = set(tuple(list(c[0]) + list(c[1])) for c in even_chars(3))
    for i in range(1, 65):
        k = i % 64
        s = [(k >> (5 - j)) & 1 for j in range(6)]     # MSB first
        delta = [s[0:3], s[3:6]]
        if tuple(s) in ev:
            c1 = [[0] + delta[0], [0] + delta[1]]
            c2 = [[0] + delta[0], [1] + delta[1]]
            v1 = thetas[TCharToIndex(c1)]
            v2 = thetas[TCharToIndex(c2)]
            g3[i] = mpmath.sqrt(v1 * v2)
        else:
            g3[i] = mpmath.mpc(0)
    return g3


def fix_g3_signs(g3):
    """Use Riemann's quartic relations to fix the signs of the genus-3 thetas."""
    d = {}
    for c in even_chars(3):
        key = tuple(list(c[0]) + list(c[1]))
        d[key] = g3[TCharToIndex(c)]
    sol, rows, used = g3signs.solve(d, verbose=False)
    print("   sign system: %d blocks, %d equations, solution found: %s"
          % (used, len(rows), sol is not None))
    out = list(g3)
    for i, c in enumerate(g3signs._chars()):
        if sol[i]:
            out[TCharToIndex(c)] = -out[TCharToIndex(c)]
    return out


def reconstruct(Pi, dps=200, verbose=True):
    mpmath.mp.dps = dps
    Pi1 = [row[:4] for row in Pi]
    Pi2 = [row[4:] for row in Pi]
    PiJ = [Pi2[i] + Pi1[i] for i in range(4)]      # HPS: HorizontalJoin(Pi2,Pi1)
    A = [row[:4] for row in PiJ]
    B = [row[4:] for row in PiJ]
    tau = nm.mul(nm.inv(A), B)
    if verbose:
        print("theta constants...")
    thetas = [None] + [acb_to_mpc(theta_constants(tau, dps=dps)[i]) for i in range(1, 257)]
    if verbose:
        print("genus-3 thetas via Farkas...")
    g3 = farkas_g3(thetas)
    if verbose:
        print("fixing signs...")
    g3 = fix_g3_signs(g3)
    if verbose:
        print("bitangents...")
    bits = cv.compute_bitangents(g3)
    if verbose:
        print("   %d bitangents" % len(bits))
    idx = [9, 22, 3, 19, 16, 8, 11, 0, 4, 10]      # Magma [10,23,4,20,17,9,12,1,5,11]
    chosen = [bits[i] for i in idx]
    if verbose:
        print("tritangent planes (theta derivatives)...")
    flat = []
    for p in rec.TRITANGENTSYS:
        flat.extend(p)
    planes = rec.tritangent_planes(A, tau, flat, dps=dps)
    pairs = [(planes[2 * i], planes[2 * i + 1]) for i in range(10)]
    if verbose:
        print("curve...")
    quadric, cubic = cv.compute_curve(chosen, pairs)
    return quadric, cubic, tau, thetas


def main():
    dps = 200
    if "--dps" in sys.argv:
        dps = int(sys.argv[sys.argv.index("--dps") + 1])
    Pi = load_Pi()
    quadric, cubic, tau, thetas = reconstruct(Pi, dps=dps)
    print("\nquadric coefficients:")
    for m, c in sorted(quadric.items()):
        print("  ", m, mpmath.nstr(c, 12))
    print("\ncubic coefficients:")
    for m, c in sorted(cubic.items()):
        print("  ", m, mpmath.nstr(c, 12))


if __name__ == "__main__":
    main()
