"""Polynomial utilities (dense dicts) over mpmath, for the HPS port."""
import itertools


def pmul(f, g):
    out = {}
    for m1, c1 in f.items():
        for m2, c2 in g.items():
            m = tuple(a + b for a, b in zip(m1, m2))
            out[m] = out.get(m, 0) + c1 * c2
    return {m: c for m, c in out.items() if c != 0}


def padd(f, g):
    out = dict(f)
    for m, c in g.items():
        out[m] = out.get(m, 0) + c
    return {m: c for m, c in out.items() if c != 0}


def psub(f, g):
    return padd(f, {m: -c for m, c in g.items()})


def pscale(f, s):
    return {m: c * s for m, c in f.items()}


def monomials_degree(n, d):
    """All exponent tuples of total degree d in n variables."""
    out = []

    def rec(prefix, remaining, left):
        if len(prefix) == n - 1:
            out.append(tuple(prefix + [left]))
            return
        for k in range(left + 1):
            rec(prefix + [k], remaining, left - k)
    rec([], n, d)
    return out


def var(i, n):
    m = [0] * n
    m[i] = 1
    return {tuple(m): 1}


def linear(coeffs):
    n = len(coeffs)
    out = {}
    for i, c in enumerate(coeffs):
        if c != 0:
            m = [0] * n
            m[i] = 1
            out[tuple(m)] = c
    return out


def const(c, n):
    return {tuple([0] * n): c}


def evaluate(f, vals):
    tot = 0
    for m, c in f.items():
        t = c
        for i, e in enumerate(m):
            if e:
                t *= vals[i] ** e
        tot += t
    return tot


def homog_sqrt(F, n=4, verbose=False):
    """Magma ComputeSqrtHomogeneous: square root of a perfect-square
    homogeneous polynomial of even degree, by the triangular algorithm."""
    # degree
    deg = max(sum(m) for m in F)
    d = deg // 2
    # find the variable i0 with the largest |coefficient of x_i0^(2d)|
    best = None
    for i in range(n):
        m = [0] * n
        m[i] = 2 * d
        c = abs(F.get(tuple(m), 0))
        if best is None or c > best[0]:
            best = (c, i)
    _, i0 = best
    m0 = [0] * n
    m0[i0] = 2 * d
    coeff = F[tuple(m0)]
    Fnorm = pscale(F, 1 / coeff)
    # ret = x_i0^d
    ret = {}
    m = [0] * n
    m[i0] = d
    ret[tuple(m)] = 1
    for i in range(1, d + 1):
        rem = psub(Fnorm, pmul(ret, ret))
        # monomials of degree i in the other n-1 variables
        others = [k for k in range(n) if k != i0]
        for mexp in monomials_degree(n - 1, i):
            mon = [0] * n
            for idx, k in enumerate(others):
                mon[k] = mexp[idx]
            # coefficient of mon * x_i0^(2d - i)
            key = tuple(mon)
            key = list(key)
            key[i0] = 2 * d - i
            c = rem.get(tuple(key), 0)
            term = [0] * n
            for idx, k in enumerate(others):
                term[k] = mexp[idx]
            term[i0] = d - i
            ret[tuple(term)] = ret.get(tuple(term), 0) + c / 2
    import mpmath
    return pscale(ret, mpmath.sqrt(coeff))
