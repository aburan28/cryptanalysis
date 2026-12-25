# e1_curves.py -- Sage side: build curves, smoothness test, reference point counts (independent of e1_lib).
import numpy as np
from sage.all import GF, PolynomialRing, matrix

# the 20 monomials x^j y^k z^n t^l of total degree 3 (variables x,y,z,t of P^3)
EXPS3 = [(j, k, n, l) for j in range(4) for k in range(4 - j) for n in range(4 - j - k) for l in [3 - j - k - n]]
assert len(EXPS3) == 20

class Curves:
    def __init__(self, q):
        self.q = q
        self.K = GF(q)
        self.R4 = PolynomialRing(self.K, 'x,y,z,t')
        self.X, self.Y, self.Z, self.W = self.R4.gens()
        self.Qd = self.X * self.Y + self.W ** 2                      # the quadric cone
        self.gradQ = [self.Qd.derivative(v) for v in self.R4.gens()]
        self.Qd2 = self.X * self.Y - self.Z * self.W                  # smooth quadric (P^1 x P^1)
        self.gradQ2 = [self.Qd2.derivative(v) for v in self.R4.gens()]
        self.R1 = PolynomialRing(self.K, 'x')

    def cubic(self, coeffs):
        it = coeffs.items() if isinstance(coeffs, dict) else zip(EXPS3, coeffs)
        return self.R4({e: self.K(int(c)) for e, c in it if int(c) % self.q})

    def is_smooth_on_cone(self, C):
        """C ∩ {xy + t^2 = 0} is a smooth complete intersection  <=>  the (homogeneous) ideal
        (Q, C, 2x2 minors of Jac(Q,C)) defines only the origin  <=>  Krull dimension 0  (the vertex is excluded
        separately by C(0,0,1,0) != 0)."""
        return self.is_smooth_ci(C, self.Qd, self.gradQ)

    def is_smooth_ci(self, C, Qd, gradQ):
        """smooth complete intersection of the surface Qd = 0 with the cubic C in P^3  <=>  the homogeneous ideal
        (Qd, C, 2x2 minors of the Jacobian of (Qd, C)) has Krull dimension 0 (no geometric point but the origin)."""
        gradC = [C.derivative(v) for v in self.R4.gens()]
        J = matrix(self.R4, 2, 4, [gradQ, gradC])
        I = self.R4.ideal([Qd, C] + J.minors(2))
        return I.dimension() == 0

    def is_smooth_on_smooth_quadric(self, C):
        return self.is_smooth_ci(C, self.Qd2, self.gradQ2)

    def random_cubic_free(self, rng):
        """uniformly random cubic (20 coefficients): returns (C, coeffs list in EXPS3 order)."""
        co = [int(v) for v in rng.integers(0, self.q, size=20)]
        return self.cubic(co), co

    def random_cubic(self, rng):
        """random cubic with vertex (0:0:1:0) not on it: returns (C, coeffs list in EXPS3 order)."""
        iv = EXPS3.index((0, 0, 3, 0))
        while True:
            co = [int(v) for v in rng.integers(0, self.q, size=20)]
            if co[iv] != 0:
                return self.cubic(co), co

    def random_hyp(self, rng, uniform=False):
        """random monic squarefree degree-9 f: returns (f, [f_0, ..., f_9], r) with r = 1 + #F_q-rational roots of f,
        i.e. the number of F_q-rational Weierstrass points of y^2 = f(x) (the point at infinity is one).
        A curve with r rational Weierstrass points has exactly 10*r monic degree-9 models (for |Aut| = 2; in general
        (q(q-1)/|Aut|) * sum over Aut-orbits O of rational Weierstrass points of |O|^2), so plain model sampling
        weights curves by r.  With uniform=True a model is accepted with probability 1/r, making the sample uniform
        over isomorphism classes of curves having a rational Weierstrass point."""
        while True:
            co = [int(v) for v in rng.integers(0, self.q, size=9)] + [1]
            f = self.R1(co)
            if f.gcd(f.derivative()).degree() != 0:
                continue
            r = 1 + sum(1 for a in self.K if f(a) == 0)
            if uniform and rng.random() > 1.0 / r:
                continue
            return f, co, r

    @staticmethod
    def terms(coeffs):
        return {e: int(c) for e, c in zip(EXPS3, coeffs) if int(c)}

# ---------------- reference counts (plain Sage, used only for validation) ----------------
def sage_ruling_count(K, Cterms):
    """#C(F_Q) by explicit enumeration of the rulings and Sage's root finder (slow but independent)."""
    Rmu = PolynomialRing(K, 'mu'); mu = Rmu.gen()
    one = K(1); zero = K(0)
    def ruling(r, s):
        r2 = r * r; s2 = s * s; rs = r * s
        g = Rmu(0)
        for (j, k, n, l), c in Cterms.items():
            g += K(c) * (s2 * mu) ** j * (-r2 * mu) ** k * (rs * mu) ** l
        if g == 0:
            raise RuntimeError("vanishing ruling polynomial")
        A3 = g[3] if g.degree() >= 3 else zero
        return len(g.roots(multiplicities=False)) + (1 if A3 == 0 else 0)
    total = 0
    for r in K:
        total += ruling(r, one)
    total += ruling(one, zero)
    return total

def direct_projective_count(K, Cterms):
    """#C(F_Q) by brute-force enumeration of P^3(F_Q) (chart by chart)."""
    pts = list(K)
    def ev(x, y, z, t):
        return x * y + t * t, sum(K(c) * x ** j * y ** k * z ** n * t ** l for (j, k, n, l), c in Cterms.items())
    n = 0
    for x in pts:
        for y in pts:
            for z in pts:
                a, b = ev(x, y, z, K(1)); n += (a == 0 and b == 0)
    for x in pts:
        for y in pts:
            a, b = ev(x, y, K(1), K(0)); n += (a == 0 and b == 0)
    for x in pts:
        a, b = ev(x, K(1), K(0), K(0)); n += (a == 0 and b == 0)
    a, b = ev(K(1), K(0), K(0), K(0)); n += (a == 0 and b == 0)
    return n

def sage_hyp_count(K, f):
    """#H(F_Q) for y^2 = f(x), f of odd degree (one point at infinity)."""
    n = 1
    for a in K:
        v = f(a)
        n += 1 + (0 if v == 0 else (1 if v.is_square() else -1))
    return n

def direct_projective_count_Q(K, Cterms, quadric):
    """#C(F_Q) by brute-force enumeration of P^3(F_Q); quadric = 'xy-zt' or 'xy+t^2'."""
    pts = list(K)
    def ev(x, y, z, t):
        Qv = (x * y - z * t) if quadric == 'xy-zt' else (x * y + t * t)
        return Qv, sum(K(c) * x ** j * y ** k * z ** n * t ** l for (j, k, n, l), c in Cterms.items())
    n = 0
    for x in pts:
        for y in pts:
            for z in pts:
                a, b = ev(x, y, z, K(1)); n += (a == 0 and b == 0)
    for x in pts:
        for y in pts:
            a, b = ev(x, y, K(1), K(0)); n += (a == 0 and b == 0)
    for x in pts:
        a, b = ev(x, K(1), K(0), K(0)); n += (a == 0 and b == 0)
    a, b = ev(K(1), K(0), K(0), K(0)); n += (a == 0 and b == 0)
    return n
