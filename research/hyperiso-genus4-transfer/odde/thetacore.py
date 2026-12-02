"""thetacore.py -- theta coordinates for ppavs (genus 2), level n, field agnostic.

CONVENTIONS (Cosset-Robert, Math.Comp. 84 (2015) = eprint 2011/143, Sec. 2):
  * A = C^g/(Omega Z^g + Z^g), Omega in H_g.
  * Level-n theta functions:   theta_b(z) = Theta[0 ; b/n](z, Omega/n),
        b in (Z/n)^g,   i.e.  theta_b(z) = sum_{m in Z^g} exp(pi i m^T (Omega/n) m
                                                        + 2 pi i m^T (z + b/n)).
    There are n^g of them (a basis of H^0(L^n)); for g=2, n=2 -> 4, n=4 -> 16.
  * Indices are ints in base n, digit i = coordinate i (LSB = coordinate 0).
  * theta_b(-z) = theta_{-b}(z).

Everything is field agnostic except `theta_series` (complex only).
Field objects expose: inv(x), zero(), one(), is_zero(x); PrimeField has .p.
"""

import itertools
import math
import random

import numpy as np


# ----------------------------------------------------------------- fields
class ComplexField:
    name = "C"
    p = None

    def inv(self, x):
        return 1.0 / x

    def zero(self):
        return 0.0

    def one(self):
        return 1.0

    def is_zero(self, x, eps=1e-11):
        return abs(x) < eps

    def mul(self, a, b):
        return a * b

    def add(self, a, b):
        return a + b

    def sub(self, a, b):
        return a - b


class QuadField:
    """F_p[s]/(s^2 - d) with d a non-residue; elements are pairs (a,b) = a + b*s."""

    def __init__(self, p, d):
        self.p = int(p)
        self.d = int(d) % self.p

    def zero(self):
        return (0, 0)

    def one(self):
        return (1, 0)

    def add(self, x, y):
        return ((x[0] + y[0]) % self.p, (x[1] + y[1]) % self.p)

    def sub(self, x, y):
        return ((x[0] - y[0]) % self.p, (x[1] - y[1]) % self.p)

    def mul(self, x, y):
        a, b = x
        c, e = y
        return ((a * c + b * e * self.d) % self.p, (a * e + b * c) % self.p)

    def inv(self, x):
        a, b = x
        n = (a * a - b * b * self.d) % self.p
        ni = pow(n, -1, self.p)
        return (a * ni % self.p, (-b) * ni % self.p)

    def is_zero(self, x):
        return x[0] % self.p == 0 and x[1] % self.p == 0

    def from_int(self, k):
        return (int(k) % self.p, 0)

    def sqrt(self, x):
        """Brute-force square root in F_{p^2} (p small); returns None if none."""
        if self.is_zero(x):
            return (0, 0)
        for a in range(self.p):
            for b in range(self.p):
                y = (a, b)
                if self.mul(y, y) == (x[0] % self.p, x[1] % self.p):
                    return y
        return None

    def to_str(self, x):
        return "%d+%d*s" % x


class PrimeField:
    name = "Fp"

    def __init__(self, p):
        self.p = int(p)

    def inv(self, x):
        return pow(int(x) % self.p, -1, self.p)

    def zero(self):
        return 0

    def one(self):
        return 1

    def is_zero(self, x):
        return int(x) % self.p == 0

    def mul(self, a, b):
        return (a * b) % self.p

    def add(self, a, b):
        return (a + b) % self.p

    def sub(self, a, b):
        return (a - b) % self.p


# ------------------------------------------------------- index helpers
class Idx:
    """base-n index arithmetic for (Z/n)^g; index = sum digit_i * n^i."""

    def __init__(self, n, g):
        self.n = n
        self.g = g
        self.size = n ** g

    def digits(self, idx):
        out = []
        for _ in range(self.g):
            out.append(idx % self.n)
            idx //= self.n
        return out

    def from_digits(self, ds):
        c = 0
        for i, d in enumerate(ds):
            c += (d % self.n) * (self.n ** i)
        return c

    def neg(self, idx):
        return self.from_digits([(-d) % self.n for d in self.digits(idx)])

    def add(self, a, b):
        return self.from_digits([(x + y) % self.n
                                 for x, y in zip(self.digits(a), self.digits(b))])

    def sub(self, a, b):
        return self.from_digits([(x - y) % self.n
                                 for x, y in zip(self.digits(a), self.digits(b))])

    def all(self):
        return range(self.size)


def chars(g):
    """characters of Z(2)=(Z/2)^g as bit masks; chi(t) = (-1)^popcount(chi & t)."""
    return range(2 ** g)


def chi_sign(chi, t):
    return -1 if (bin(chi & t).count("1") & 1) else 1


def t2_indices(n, g):
    """The 2-torsion of (Z/n)^g as indices {0, n/2}^g (see riemann_relations).

    IMPORTANT (numerically validated): at level n the 2-torsion is {0,n/2}^g,
    NOT {0,1}^g.  The {0,1} embedding fails the Riemann relations for n >= 4
    (exhaustive: 182208/247808 violations at n=4), {0,n/2}^g passes
    (216064 instances, worst 7.6e-15).  For n=2 the two coincide.
    """
    two = Idx(2, g)
    step = n // 2
    I = Idx(n, g)
    return [I.from_digits([step * x for x in two.digits(u)]) for u in two.all()]


# ------------------------------------------------------- theta series
def theta_series(Om, n, z, N=None):
    """Complex theta values theta_b(z) = Theta[0;b/n](z, Omega/n) for all b.

    Returns list of length n^g (index = base-n code of b).
    """
    g = len(Om)
    if N is None:
        lam = min(Om[i][i].imag for i in range(g))
        lam = max(lam, 1e-3)
        N = max(5, int(math.ceil(math.sqrt(16.0 * n / (math.pi * lam)))))
    I = Idx(n, g)
    # phase table  W[b] = exp(2 pi i (m . digits(b))/n) for the current m
    digs = np.array([I.digits(b) for b in I.all()])          # (size, g)
    out = np.zeros(I.size, dtype=complex)
    for m in itertools.product(*[range(-N, N + 1)] * g):
        mOm = 0.0 + 0.0j
        for i in range(g):
            if m[i] == 0:
                continue
            for j in range(g):
                if m[j]:
                    mOm += m[i] * Om[i][j] * m[j]
        lin = sum(m[i] * z[i] for i in range(g))
        base = 1j * math.pi * mOm / n + 2j * math.pi * lin
        e = math.exp(base.real) * complex(math.cos(base.imag), math.sin(base.imag))
        if e == 0.0:
            continue
        s = (digs @ np.array(m)) % n
        out += e * np.exp(2j * math.pi * s / n)
    return list(out)


# --------------------------------------------------- Riemann relations
def _quad(null, I, tvals, i, j, chi, v=None, w=None, n=None):
    """sum_u chi(u) v_{i+t(u)} w_{j+t(u)} where t(u) runs over the 2-torsion indices."""
    if v is None:
        v = null
    if w is None:
        w = null
    if n is None:
        n = I.n
    masks = list(Idx(2, I.g).all())
    s = 0
    for tm, t in zip(masks, tvals):
        s += chi_sign(chi, tm) * v[I.add(i, t)] * w[I.add(j, t)]
    return s


def riemann_relations(null, n, F, nsamples=60, seed=0, verbose=False):
    """Level-n quartic Riemann relations among theta *constants* (Koizumi eq.(3), z=0).

      (sum_t chi(t) th_{i+t} th_{j+t})(sum_t chi(t) th_{k+t} th_{l+t})
    = (sum_t chi(t) th_{i'+t} th_{j'+t})(sum_t chi(t) th_{k'+t} th_{l'+t})
      with i+j+k+l = 2m,  i'=m-i, ...

    Returns (tested, worst relative residual).
    """
    rnd = random.Random(seed)
    g = int(round(math.log(len(null), n)))
    I = Idx(n, g)
    two = Idx(2, g)
    tvals = list(two.all())
    scale = max(abs(x) for x in null) ** 4
    worst = 0.0
    tested = 0
    for _ in range(nsamples):
        i, j, k, m = [I.from_digits([rnd.randrange(n) for _ in range(g)]) for _ in range(4)]
        l = I.sub(I.sub(I.sub(I.add(m, m), i), j), k)
        chi = rnd.choice(list(chars(g)))
        ip, jp, kp, lp = I.sub(m, i), I.sub(m, j), I.sub(m, k), I.sub(m, l)
        lhs = _quad(null, I, tvals, i, j, chi) * _quad(null, I, tvals, k, l, chi)
        rhs = _quad(null, I, tvals, ip, jp, chi) * _quad(null, I, tvals, kp, lp, chi)
        den = max(abs(lhs), abs(rhs))
        if den < 1e-9 * scale:        # degenerate instance (both sides numerically 0)
            continue
        tested += 1
        rel = abs(lhs - rhs) / den
        worst = max(worst, rel)
        if verbose and rel > 1e-9:
            print("   violation", i, j, k, l, m, chi, rel)
    return tested, worst


def field_riemann(null, n, F, nsamples=60, seed=0):
    """Exact version of riemann_relations over F_p. Returns (tested, #violations)."""
    rnd = random.Random(seed)
    g = int(round(math.log(len(null), n)))
    I = Idx(n, g)
    tvals = t2_indices(n, g)
    viol = 0
    tested = 0
    for _ in range(nsamples):
        i, j, k, m = [I.from_digits([rnd.randrange(n) for _ in range(g)]) for _ in range(4)]
        l = I.sub(I.sub(I.sub(I.add(m, m), i), j), k)
        chi = rnd.choice(list(chars(g)))
        ip, jp, kp, lp = I.sub(m, i), I.sub(m, j), I.sub(m, k), I.sub(m, l)
        lhs = F.mul(_quad(null, I, tvals, i, j, chi), _quad(null, I, tvals, k, l, chi))
        rhs = F.mul(_quad(null, I, tvals, ip, jp, chi), _quad(null, I, tvals, kp, lp, chi))
        tested += 1
        if lhs != rhs:
            viol += 1
    return tested, viol


# --------------------------------------------------- linear algebra
def solve_linear(rows, rhs, ncol, F):
    """Solve an overdetermined system.  Complex: numpy least squares (stable).
    Finite field: exact Gauss elimination with the first nonzero pivot."""
    if isinstance(F, ComplexField):
        A = np.array(rows, dtype=complex)
        b = np.array(rhs, dtype=complex)
        sol, *_ = np.linalg.lstsq(A, b, rcond=None)
        return list(sol)
    A = [(list(r), b) for r, b in zip(rows, rhs)]
    nrow = len(A)
    piv = []
    r = 0
    for c in range(ncol):
        pr = None
        for rr in range(r, nrow):
            if not F.is_zero(A[rr][0][c]):
                pr = rr
                break
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        inv = F.inv(A[r][0][c])
        A[r] = ([F.mul(x, inv) for x in A[r][0]], F.mul(A[r][1], inv))
        for rr in range(nrow):
            if rr != r and not F.is_zero(A[rr][0][c]):
                f = A[rr][0][c]
                A[rr] = ([F.sub(x, F.mul(f, y)) for x, y in zip(A[rr][0], A[r][0])],
                         F.sub(A[rr][1], F.mul(f, A[r][1])))
        piv.append(c)
        r += 1
        if r == nrow:
            break
    sol = [F.zero()] * ncol
    for i, c in enumerate(piv):
        sol[c] = A[i][1]
    return sol


def rank_of(rows, ncol, F):
    A = [list(r) for r in rows]
    nrow = len(A)
    r = 0
    for c in range(ncol):
        pr = None
        for rr in range(r, nrow):
            if not F.is_zero(A[rr][c]):
                pr = rr
                break
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        inv = F.inv(A[r][c])
        A[r] = [F.mul(x, inv) for x in A[r]]
        for rr in range(nrow):
            if rr != r and not F.is_zero(A[rr][c]):
                f = A[rr][c]
                A[rr] = [F.sub(x, F.mul(f, y)) for x, y in zip(A[rr], A[r])]
        r += 1
    return r


# --------------------------------------------------- differential addition
def diff_add_equations(vx, vy, vxmy, null, n, F, maxeq_per_row=6):
    """Build the linear system for u = theta(x+y) from C-R eq. (4).

    (sum_t chi(t) th_{i+t}(x+y) th_{j+t}(x-y)) (sum_t chi(t) th_{k+t}(0) th_{l+t}(0))
  = (sum_t chi(t) th_{-i'+t}(y) th_{j'+t}(y)) (sum_t chi(t) th_{k'+t}(x) th_{l'+t}(x))

    The left factor depends on u only through the row  (chi(c-i) th_{j+c-i}(x-y))_c,
    so we enumerate ALL (i,j,chi) (that is what makes the system full rank) and
    for each a few (m,k) to obtain equations with non-vanishing denominators.
    """
    g = int(round(math.log(len(null), n)))
    I = Idx(n, g)
    tvals = t2_indices(n, g)
    tmasks = list(Idx(2, g).all())
    rows, rhs = [], []
    for i in I.all():
        for j in I.all():
            for chi in chars(g):
                # coefficient row: sum_c u_c chi(c-i) th_{j+c-i}(x-y)
                row = [F.zero()] * I.size
                for tm, t in zip(tmasks, tvals):
                    c = I.add(i, t)
                    row[c] = F.add(row[c], F.mul(chi_sign(chi, tm), vxmy[I.add(j, t)]))
                if all(F.is_zero(x) for x in row):
                    continue
                neq = 0
                for m in I.all():
                    for k in I.all():
                        l = I.sub(I.sub(I.sub(I.add(m, m), i), j), k)
                        ip, jp, kp, lp = I.sub(m, i), I.sub(m, j), I.sub(m, k), I.sub(m, l)
                        den = _quad(null, I, tvals, k, l, chi)      # th_k(0)th_l(0)
                        if F.is_zero(den):
                            continue
                        a = 0
                        for tm, t in zip(tmasks, tvals):
                            a += chi_sign(chi, tm) * vy[I.add(I.neg(ip), t)] * vy[I.add(jp, t)]
                        b = 0
                        for tm, t in zip(tmasks, tvals):
                            b += chi_sign(chi, tm) * vx[I.add(kp, t)] * vx[I.add(lp, t)]
                        rows.append(row)
                        rhs.append(F.mul(F.mul(a, b), F.inv(den)))
                        neq += 1
                        if neq >= maxeq_per_row:
                            break
                    if neq >= maxeq_per_row:
                        break
    return rows, rhs


def diff_add(vx, vy, vxmy, null, n, F):
    """Affine differential addition: theta(x+y) from exact lifts at x, y, x-y."""
    rows, rhs = diff_add_equations(vx, vy, vxmy, null, n, F)
    g = int(round(math.log(len(null), n)))
    I = Idx(n, g)
    return solve_linear(rows, rhs, I.size, F)


def ext_add_equations(vx, vy, null, n, F, maxeq=240):
    """Extended differential addition (C-R eq. (3) with x1=x+y, y1=x, u1=y, v1=0):
       S(x+y, x, i,j,chi) S(y, 0, k,l,chi) = S(0, y, i',j',chi) S(x, x+y, k',l',chi)
    Homogeneous linear system for u = theta(x+y).  Returns list of rows.
    """
    g = int(round(math.log(len(null), n)))
    I = Idx(n, g)
    tvals = t2_indices(n, g)
    tmasks = list(Idx(2, g).all())
    rows = []
    stop = False
    for i in I.all():
        if stop:
            break
        for j in I.all():
            if stop:
                break
            for chi in chars(g):
                rowA = [F.zero()] * I.size      # coefficients of u in S(x+y,x,i,j)
                for tm, t in zip(tmasks, tvals):
                    c = I.add(i, t)
                    rowA[c] = F.add(rowA[c], F.mul(chi_sign(chi, tm), vx[I.add(j, t)]))
                neq = 0
                for m in I.all():
                    for k in I.all():
                        l = I.sub(I.sub(I.sub(I.add(m, m), i), j), k)
                        ip, jp, kp, lp = I.sub(m, i), I.sub(m, j), I.sub(m, k), I.sub(m, l)
                        D1 = F.zero()            # S(y,0,k,l,chi) = sum chi  th_{k+t}(y) th_{l+t}(0)
                        for tm, t in zip(tmasks, tvals):
                            D1 = F.add(D1, F.mul(chi_sign(chi, tm),
                                                 F.mul(vy[I.add(k, t)], null[I.add(l, t)])))
                        S0 = F.zero()            # S(0,y,i',j',chi)
                        for tm, t in zip(tmasks, tvals):
                            S0 = F.add(S0, F.mul(chi_sign(chi, tm),
                                                 F.mul(null[I.add(ip, t)], vy[I.add(jp, t)])))
                        rowB = [F.zero()] * I.size   # coefficients of u in S(x,x+y,k',l')
                        for tm, t in zip(tmasks, tvals):
                            c = I.add(lp, t)
                            rowB[c] = F.add(rowB[c], F.mul(chi_sign(chi, tm), vx[I.add(kp, t)]))
                        row = [F.sub(F.mul(rowA[c], D1), F.mul(S0, rowB[c])) for c in range(I.size)]
                        if all(F.is_zero(x) for x in row):
                            continue
                        rows.append(row)
                        neq += 1
                        if neq >= maxeq or len(rows) >= maxeq:
                            stop = True
                            break
                    if stop:
                        break
    return rows


def ext_add(vx, vy, null, n, F):
    """theta(x+y) up to scale, from theta(x), theta(y) and the null point."""
    rows = ext_add_equations(vx, vy, null, n, F)
    return null_vector(rows, n, F)


def null_vector(rows, n, F, ncol=None):
    """A nonzero vector in the kernel of the rows (dim assumed 1)."""
    if ncol is None:
        ncol = len(rows[0])
    if isinstance(F, ComplexField):
        A = np.array(rows, dtype=complex)
        _, s, Vh = np.linalg.svd(A)
        v = Vh[-1, :]
        return list(v / v[np.argmax(np.abs(v))])
    m = [list(r) for r in rows]
    nrow = len(m)
    piv_cols = []
    r = 0
    for c in range(ncol):
        pr = None
        for rr in range(r, nrow):
            if not F.is_zero(m[rr][c]):
                pr = rr
                break
        if pr is None:
            continue
        m[r], m[pr] = m[pr], m[r]
        inv = F.inv(m[r][c])
        m[r] = [F.mul(x, inv) for x in m[r]]
        for rr in range(nrow):
            if rr != r and not F.is_zero(m[rr][c]):
                f = m[rr][c]
                m[rr] = [F.sub(x, F.mul(f, y)) for x, y in zip(m[rr], m[r])]
        piv_cols.append(c)
        r += 1
        if r == nrow:
            break
    free = [c for c in range(ncol) if c not in piv_cols]
    assert free, "no kernel vector"
    v = [F.zero()] * ncol
    v[free[-1]] = F.one()
    for i, c in enumerate(piv_cols):
        s = F.zero()
        for f in free:
            s = F.add(s, F.mul(m[i][f], v[f]))
        v[c] = F.sub(F.zero(), s)
    return v
