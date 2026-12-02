"""Theta constants and characteristic utilities for genus-4 reconstruction.

Wraps python-flint's acb_theta (FLINT >= 3) to compute the 256 level-2 theta
constants, in the *Magma indexing* used by Hanselman-Pieper-Schiavone
(reconstructing-g4):

    TCharToIndex([a1..ag],[b1..bg]) =
        sum_i a_i 2^(2g-i) + sum_i b_i 2^(g-i)      (0 mapped to 2^(2g))

FLINT encodes the characteristic (a,b) as the integer whose 2g binary digits,
most significant first, are a_0,...,a_{g-1},b_0,...,b_{g-1}, and orders the
2^(2g) values by that integer.  Hence

    flint_index = TCharToIndex(cha)  for  TCharToIndex(cha) != 2^(2g)
    flint_index = 0                  for  TCharToIndex(cha) == 2^(2g)

which is exactly the shift performed by the Magma wrapper `ComputeThetas`
(`th[2..] cat [th[1]]`).

Usage:
    from g4theta import theta_constants, TCharToIndex, IndexToTChar, even_chars
    th = theta_constants(tau, dps=300)     # list of length 257 (index 0 unused)
"""

import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_VENDOR = os.path.join(os.path.dirname(_HERE), "vendor")
if _VENDOR not in sys.path:
    sys.path.insert(0, _VENDOR)

import mpmath
from flint import acb, acb_mat, ctx as flint_ctx


# ---------------------------------------------------------------- characteristics

def TCharToIndex(cha, g=None):
    """Magma TCharToIndex.  cha = [a, b], entries 0/1 (lists of length g)."""
    a, b = cha
    g = len(a) if g is None else g
    s = 0
    for i in range(g):
        s += (int(a[i]) % 2) * 2 ** (2 * g - 1 - i)   # a_1 MSB
        s += (int(b[i]) % 2) * 2 ** (g - 1 - i)       # b_1 at 2^(g-1)
    return s if s != 0 else 2 ** (2 * g)


def IndexToTChar(index, g):
    """Magma IndexToTChar: inverse of TCharToIndex (index in 1..2^(2g))."""
    s = index % (2 ** (2 * g))
    bits = [(s >> (2 * g - 1 - i)) & 1 for i in range(2 * g)]
    return [bits[:g], bits[g:]]


def even_chars(g=4):
    """All even theta characteristics (a.b = 0 mod 2), ordered by TCharToIndex."""
    out = []
    for idx in range(2 ** (2 * g)):
        cha = IndexToTChar(idx + 1, g)     # idx+1: avoid the 2^(2g) special case
        a, b = cha
        if sum(int(a[i]) * int(b[i]) for i in range(g)) % 2 == 0:
            out.append(cha)
    return out


def is_even_vector(v):
    v = list(v)
    g = len(v) // 2
    w1, w2 = v[:g], v[g:]
    return sum(int(w1[i]) * int(w2[i]) for i in range(g)) % 2 == 0


def char_to_magma_theta_index(cha, g=4):
    return TCharToIndex(cha, g)


def theta_list_index(cha, g=4):
    """Position in a 0-based list of 2^(2g) flint values, given a characteristic."""
    a, b = cha
    s = 0
    for i in range(g):
        s = 2 * s + (int(a[i]) % 2)
    for i in range(g):
        s = 2 * s + (int(b[i]) % 2)
    return s


# ---------------------------------------------------------------- theta constants

def set_dps(dps):
    """Set FLINT working precision so that ~dps decimal digits are correct."""
    flint_ctx.prec = int(dps * 3.3219280948873626) + 30


def _py_to_acb(x):
    if isinstance(x, acb):
        return x
    if isinstance(x, mpmath.mpc):
        return acb(str(mpmath.re(x)), str(mpmath.im(x)))
    if isinstance(x, complex):
        return acb(repr(x.real), repr(x.imag))
    return acb(str(x))


def _to_acb_mat(M, symmetrize=True):
    g = len(M)
    rows = [[_py_to_acb(M[i][j]) for j in range(g)] for i in range(g)]
    if symmetrize and g > 1:
        for i in range(g):
            for j in range(i + 1, g):
                s = (rows[i][j] + rows[j][i]) / 2
                rows[i][j] = s
                rows[j][i] = s
    return acb_mat(rows)


def theta_all(tau, dps=300, square=False, symmetrize=True):
    """Return the 2^(2g) theta constants (or squares) in FLINT order (list)."""
    set_dps(dps)
    T = _to_acb_mat(tau, symmetrize=symmetrize)
    g = len(tau)
    z = acb_mat([[acb(0)] for _ in range(g)])
    vals = T.theta(z, square=square)
    # vals: 1 x 2^(2g) acb_mat
    return [vals[0, i] for i in range(2 ** (2 * g))]


def theta_constants(tau, dps=300, square=False, symmetrize=True):
    """Magma-indexed theta constants: list of length 2^(2g)+1, index 0 unused.

    thetas[TCharToIndex(cha)] = theta_cha(0, tau)
    (thetas[2^(2g)] is theta at the all-zero characteristic).
    """
    g = len(tau)
    n = 2 ** (2 * g)
    vals = theta_all(tau, dps=dps, square=square, symmetrize=symmetrize)
    out = [None] * (n + 1)
    for i in range(n):
        out[i if i != 0 else n] = vals[i]
    return out


def theta_jets(tau, z, ord=1, dps=300):
    """Taylor coefficients of theta_{a,b}(z,tau) up to total order ord.

    Returns (list indexed like theta_constants of the coefficient vectors).
    FLINT orders jet tuples by total order then reverse-lexicographic.
    For ord=1 with g variables the coefficients are [theta, d/dz_0, ...,
    d/dz_{g-1}] in FLINT's ordering (normalised as Taylor coefficients, i.e.
    already divided by the factorial).
    """
    set_dps(dps)
    T = _to_acb_mat(tau)
    g = len(tau)
    Z = acb_mat([[_py_to_acb(zi)] for zi in z])
    jets = T.theta_jets(Z, ord)
    n = 2 ** (2 * g)
    njet = jets.ncols()
    out = [None] * (n + 1)
    for i in range(n):
        vec = [jets[i, j] for j in range(njet)]
        out[i if i != 0 else n] = vec
    return out


# ---------------------------------------------------------------- conversions

def _arb_to_mpf(a):
    s = str(a.mid()).strip()
    if s.startswith("["):
        s = s[1:]
    if s.endswith("]"):
        s = s[:-1]
    if " +/- " in s:
        s = s.split(" +/- ")[0]
    return mpmath.mpf(s)


def acb_to_mpc(x, dps=None):
    """Convert a flint acb to an mpmath mpc (taking midpoints)."""
    if dps is not None:
        mpmath.mp.dps = dps
    return mpmath.mpc(_arb_to_mpf(x.real), _arb_to_mpf(x.imag))


def to_mpc_list(vals, dps=None):
    return [acb_to_mpc(x, dps=dps) for x in vals]


if __name__ == "__main__":
    # smoke test on a small genus-2 matrix
    mpmath.mp.dps = 50
    tau = [[mpmath.mpc(1.2, 2.1), mpmath.mpc(0.1, 0.4)],
           [mpmath.mpc(0.1, 0.4), mpmath.mpc(0.9, 1.7)]]
    th = theta_constants(tau, dps=50)
    print("TCharToIndex([[0,0],[0,0]]) =", TCharToIndex([[0, 0], [0, 0]]))
    print("theta_00 =", th[TCharToIndex([[0, 0], [0, 0]])])
