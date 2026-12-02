"""Riemann quartic relations for genus-3 theta constants.

For every 2-dimensional totally singular subspace W = <b1,b2> of (Z/2)^6 with
respect to the Weil pairing, the three cosets of W give products

    P_j = prod_{c in coset_j} theta_c ,      j = 1,2,3

which satisfy a linear relation   sum_j c_j P_j = 0   with c_j = +-1.

The coefficients c_j are *universal*: they depend only on the labelling of the
characteristics (our TCharToIndex convention), not on the curve.  We therefore
calibrate them once on a genuine genus-3 period matrix (a smooth plane quartic,
period matrix from Sage's RiemannSurface) and cache them in
`data/g3_relation_coeffs.json`.  See STATUS.md.

The resulting sign system has rank 29 on the 36 even theta constants, i.e. a
7-dimensional solution space, which is exactly the Heisenberg group; the
moduli ratios of ModuliFromTheta are invariant under it, so any solution gives
the same curve.
"""
import os
import sys
import json

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath
import gf2
from g4theta import even_chars, TCharToIndex

CACHE = os.path.join(HERE, "..", "data", "g3_relation_coeffs.json")


def Jmat(n=3, upper_only=False):
    Z = gf2.zeros(n, n)
    I = gf2.identity(n)
    if upper_only:
        return gf2.block_matrix([[Z, I], [Z, Z]])
    return gf2.block_matrix([[Z, I], [I, Z]])


def bil(a, b, M):
    return sum(a[i] * M[i][j] * b[j] for i in range(len(a)) for j in range(len(a))) % 2


def add(a, b):
    return tuple((a[i] + b[i]) % 2 for i in range(len(a)))


def _all_vectors(n=6):
    return [tuple((k >> (n - 1 - i)) & 1 for i in range(n)) for k in range(2 ** n)]


def blocks():
    """All 2-dim totally singular subspaces W with 3 even cosets.

    Returns a list of (b1, b2, cosets) where cosets is a list of 3 tuples of 4
    characteristic vectors (with the zero-coset first when present)."""
    J = Jmat(3)
    J1 = Jmat(3, upper_only=True)
    evenset = set(tuple(list(c[0]) + list(c[1])) for c in even_chars(3))
    V = _all_vectors()
    nz = [v for v in V if any(v)]
    out = []
    seen = set()
    for b1 in nz:
        for b2 in nz:
            if b1 == b2 or add(b1, b2) in (b1, b2):
                continue
            if bil(b1, b1, J1) != 0 or bil(b2, b2, J1) != 0 or bil(b1, b2, J) != 0:
                continue
            key = tuple(sorted([b1, b2, add(b1, b2)]))
            if key in seen:
                continue
            seen.add(key)
            reps = []
            used = set()
            for v in V:
                cos = (v, add(v, b1), add(v, b2), add(add(v, b1), b2))
                k2 = frozenset(cos)
                if k2 in used:
                    continue
                used.add(k2)
                if all(c in evenset for c in cos):
                    reps.append(cos)
            if len(reps) != 3:
                continue
            # put the coset containing 0 first
            reps.sort(key=lambda c: (0,) * 6 not in c)
            out.append((b1, b2, reps))
    return out


def calibrate(tau=None, dps=80, verbose=False):
    """Compute the universal relation coefficients from a genuine genus-3 tau."""
    if tau is None:
        from sage.schemes.riemann_surfaces.riemann_surface import RiemannSurface
        R = __import__("sage.all", fromlist=["PolynomialRing", "QQ"])
        PR = R.PolynomialRing(R.QQ, "x,y")
        x, y = PR.gens()
        S = RiemannSurface(x ** 4 + y ** 4 + 1 - 3 * x ** 2 * y ** 2 + x * y, prec=100)
        Mp = S.riemann_matrix()
        mpmath.mp.dps = dps
        tau = [[mpmath.mpc(mpmath.mpf(str(Mp[i, j].real())), mpmath.mpf(str(Mp[i, j].imag())))
                for j in range(3)] for i in range(3)]
    from g4theta import theta_constants, acb_to_mpc
    mpmath.mp.dps = dps
    th = theta_constants(tau, dps=dps)
    vals = {tuple(list(c[0]) + list(c[1])): acb_to_mpc(th[TCharToIndex(c)])
            for c in even_chars(3)}
    bs = blocks()
    coeffs = []
    for (b1, b2, reps) in bs:
        P = []
        for j in range(3):
            p = mpmath.mpc(1)
            for c in reps[j]:
                p *= vals[c]
            P.append(p)
        sc = max(abs(p) for p in P)
        best = None
        for s1 in (1, -1):
            for s2 in (1, -1):
                tot = abs(P[0] + s1 * P[1] + s2 * P[2])
                if best is None or tot < best[0]:
                    best = (tot, s1, s2)
        if best[0] > 1e-20 * sc:
            raise ValueError("calibration failed for block %s" % (b1, b2))
        coeffs.append([1, best[1], best[2]])
    return coeffs


def load_coeffs():
    """Return (blocks, coeffs); the blocks are recomputed (deterministic) and the
    universal coefficients are calibrated once and cached."""
    bs = blocks()
    if os.path.exists(CACHE):
        with open(CACHE) as f:
            d = json.load(f)
        co = d["coeffs"]
        if len(co) != len(bs):
            co = calibrate()
    else:
        co = calibrate()
    if not os.path.exists(CACHE):
        with open(CACHE, "w") as f:
            json.dump({"blocks": [[list(b1), list(b2)] for (b1, b2, _) in bs],
                       "coeffs": co}, f)
    return bs, co


def char_index():
    return {tuple(list(c[0]) + list(c[1])): i
            for i, c in enumerate(sorted(even_chars(3), key=lambda c: tuple(list(c[0]) + list(c[1]))))}


def sign_system(thetas, verbose=False):
    """Build the GF(2) system for the sign bits x_c (theta_c -> (-1)^{x_c} theta_c).

    thetas: dict 6-tuple -> complex value (arbitrary branch).
    Returns rows, rhs, coeffs, blocks.
    """
    bs, co = load_coeffs()
    idx = char_index()
    rows, rhs = [], []
    for (b1, b2, reps), c in zip(bs, co):
        P = []
        for j in range(3):
            p = mpmath.mpc(1)
            for ch in reps[j]:
                p *= thetas[ch]
            P.append(p)
        sc = max(abs(p) for p in P)
        best = None
        for s1 in (1, -1):
            for s2 in (1, -1):
                tot = abs(c[0] * P[0] + c[1] * s1 * P[1] + c[2] * s2 * P[2])
                if best is None or tot < best[0]:
                    best = (tot, s1, s2)
        if best[0] > 1e-18 * sc:
            if verbose:
                print("block %s: residual %.3e (skipped)" % ((b1, b2), float(best[0] / sc)))
            continue
        s = [1, best[1], best[2]]
        # require  prod_{c in coset j} eps_c = s_j / c_j
        for j in range(3):
            row = [0] * 36
            for ch in reps[j]:
                row[idx[ch]] = 1 - row[idx[ch]]
            rows.append(row)
            # s_j = prod of the sign flips eps over coset j
            rhs.append(0 if s[j] == 1 else 1)
    return rows, rhs, co, bs


def solve(thetas, verbose=False):
    rows, rhs, co, bs = sign_system(thetas, verbose=verbose)
    if not rows:
        return None, rows, rhs
    return gf2.solve(rows, rhs), rows, rhs


def apply_signs(thetas, sol):
    out = dict(thetas)
    for i, c in enumerate(sorted(even_chars(3), key=lambda c: tuple(list(c[0]) + list(c[1])))):
        key = tuple(list(c[0]) + list(c[1]))
        if sol[i]:
            out[key] = -out[key]
    return out
