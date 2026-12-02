"""Rational reconstruction for the modular example (Magma's
RationalReconstructCurveG4, second half).

After ComputeCurve gives (quadric, cubic) over C in the theta coordinates, we
use the five tritangent planes attached to `tritangentbasis` to build a
coordinate change M such that the rescaled equations have rational
coefficients, and recognise them with continued fractions.
"""
import os
import sys
import json

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath
import numpy as np
from fractions import Fraction

import driver as rr
import curve as cv
import reconstruction as rec
import numeric as nm
import poly
from g4theta import theta_constants, theta_jets, TCharToIndex, acb_to_mpc, even_chars

DPS = 300

TRITANGENTBASIS = [
    [1, 1, 1, 0, 1, 1, 1, 0],
    [1, 0, 1, 0, 0, 0, 1, 0],
    [1, 1, 1, 0, 0, 0, 1, 0],
    [1, 0, 1, 0, 0, 1, 1, 0],
    [0, 1, 1, 0, 0, 1, 0, 0],
]


def load_alpha67():
    d = json.load(open(os.path.join(HERE, "..", "data", "alpha67_bitangent.json")))
    return [mpmath.mpc(d[0][0], d[0][1]), mpmath.mpc(d[1][0], d[1][1]), mpmath.mpc(1)]


def build_curve(dps=DPS):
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
    mods = cv.moduli_from_theta(g3)
    bits = cv.bitangents_from_moduli(mods)
    bits[22] = load_alpha67()
    flat = []
    for p in rec.TRITANGENTSYS:
        flat.extend(p)
    planes = rec.tritangent_planes(A, tau, flat, dps=dps)
    pairs = [(planes[2 * i], planes[2 * i + 1]) for i in range(10)]
    choice = [9, 22, 3, 19, 16, 8, 11, 0, 4, 10]
    q, k = cv.compute_curve([bits[i] for i in choice], pairs)
    # the five tritangent planes of the "basis"
    basisplanes = rec.tritangent_planes(A, tau, TRITANGENTBASIS, dps=dps)
    return q, k, basisplanes, tau, A


def substitute_linear(F, Minv):
    """F(Minv * x) for a 4-variable polynomial dict and a 4x4 matrix Minv."""
    out = {}
    for m, c in F.items():
        p = {tuple([0] * 4): mpmath.mpc(1)}
        for idx in range(4):
            for _ in range(m[idx]):
                np2 = {}
                for key, cf in p.items():
                    for j in range(4):
                        kk = list(key)
                        kk[j] += 1
                        np2[tuple(kk)] = np2.get(tuple(kk), mpmath.mpc(0)) + cf * Minv[idx][j]
                p = np2
        for key, cf in p.items():
            out[key] = out.get(key, mpmath.mpc(0)) + c * cf
    return out


def rationalize(z, maxden=10**40):
    """Best rational approximation of a complex number with rational real and
    imaginary parts (None if it does not converge)."""
    re = mpmath.re(z)
    im = mpmath.im(z)
    if abs(im) < mpmath.mpf(10) ** (-2 * DPS // 3) * max(1, abs(re)):
        fr = Fraction(int(mpmath.floor(re * maxden + mpmath.mpf('0.5'))), maxden)
        cand = fr.limit_denominator(maxden)
        if abs(mpmath.mpf(cand.numerator) / cand.denominator - re) < mpmath.mpf(10) ** (-DPS // 2):
            return (cand, Fraction(0))
    fr = Fraction(int(mpmath.floor(re * maxden + mpmath.mpf('0.5'))), maxden).limit_denominator(maxden)
    fi = Fraction(int(mpmath.floor(im * maxden + mpmath.mpf('0.5'))), maxden).limit_denominator(maxden)
    err = max(abs(mpmath.mpf(fr.numerator) / fr.denominator - re),
              abs(mpmath.mpf(fi.numerator) / fi.denominator - im))
    if err < mpmath.mpf(10) ** (-DPS // 2):
        return (fr, fi)
    return None


def main():
    q, k, planes5, tau, A = build_curve()
    # Magma: TtoS := Matrix(TTB[1..4]); D := diag(Vector(TTB[5])*TtoS^-1);
    #        M := TtoS^-1 * D^-1;  substitute x -> M^-1 x
    TtoS = [[planes5[i][j] for j in range(4)] for i in range(4)]
    TtoSinv = nm.inv(nm.mat(TtoS))
    v = [sum(planes5[4][i] * TtoSinv[i][j] for i in range(4)) for j in range(4)]
    D = [[1 / v[i] if i == j else mpmath.mpc(0) for j in range(4)] for i in range(4)]
    M = nm.mul(nm.mat(TtoSinv), nm.mat(D))
    Minv = nm.inv(M)
    q2 = substitute_linear(q, Minv)
    k2 = substitute_linear(k, Minv)
    # normalise (divide by the leading coefficient)
    def leading(F):
        return F[max(F, key=lambda m: (sum(m), m))]
    lq = leading(q2)
    q3 = poly.pscale(q2, 1 / lq)
    lk = leading(k2)
    k3 = poly.pscale(k2, 1 / lk)
    print("rescaled quadric coefficients (should be rational):")
    ok = True
    for m, c in sorted(q3.items()):
        r = rationalize(c)
        print("   ", m, mpmath.nstr(c, 12), "->", r)
        if r is None:
            ok = False
    print("rescaled cubic coefficients:")
    for m, c in sorted(k3.items()):
        r = rationalize(c)
        print("   ", m, mpmath.nstr(c, 12), "->", r)
        if r is None:
            ok = False
    print("\nall rational:", ok)


if __name__ == "__main__":
    main()
