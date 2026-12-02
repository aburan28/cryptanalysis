"""Reconstruction of a genus-4 non-hyperelliptic curve from theta constants.

Two independent pieces:

(A) Tritangent planes.  Instead of the Jacobi-derivative-formula route of
    HPS's ComputeTritangents (which needs signs.m + azygetic.m and depends on
    Magma's internal choices), we compute the 120 tritangent planes directly
    from theta derivatives with FLINT:

        plane(chi) = (d/dz_0 theta_chi, ..., d/dz_3 theta_chi)(0, tau) * Pi1^{-1}

    This is exactly what auxiliary.m:TritangentPlanes does, and it is
    mathematically equivalent (the derivative formula is a way to compute the
    same numbers).

(B) The quadric and the cubic.
    * Q = sum_i v_i (H_i.x)(H'_i.x) where v is the unique linear relation among
      the ten symmetric rank-2 quadrics H_i H'_i^T (Milne/HPS).
    * The cubic is recovered from Q and the ten tritangent planes by linear
      algebra: for a tritangent plane H with conic c = Q cap H, the restriction
      K|_c must be a square of a binary cubic (the three double points).  Being
      a square is a linear condition on K (membership in a 4-dim subspace of the
      7-dim space of binary sextics), giving 3 linear conditions per plane.
      The solutions are K and the 4-dim space Q*H^0(O(1)); quotienting by the
      latter gives the cubic (up to a scalar).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath
import numeric as nm
from g4theta import theta_jets, theta_constants, TCharToIndex, even_chars, acb_to_mpc


# The ten pairs of odd characteristics from reconstruction.m:ComputeTritangents
TRITANGENTSYS = [
    [[0, 1, 1, 0, 0, 1, 0, 0], [0, 1, 1, 0, 1, 1, 0, 0]],
    [[0, 1, 0, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 1, 0, 0]],
    [[0, 1, 0, 1, 0, 1, 0, 0], [0, 1, 0, 1, 1, 1, 0, 0]],
    [[0, 1, 1, 1, 0, 1, 0, 0], [0, 1, 1, 1, 1, 1, 0, 0]],
    [[0, 1, 0, 1, 0, 1, 1, 0], [0, 1, 0, 1, 1, 1, 1, 0]],
    [[0, 1, 0, 0, 0, 1, 1, 0], [0, 1, 0, 0, 1, 1, 1, 0]],
    [[0, 1, 0, 0, 0, 1, 1, 1], [0, 1, 0, 0, 1, 1, 1, 1]],
    [[0, 1, 1, 1, 0, 1, 1, 1], [0, 1, 1, 1, 1, 1, 1, 1]],
    [[0, 1, 0, 0, 0, 1, 0, 1], [0, 1, 0, 0, 1, 1, 0, 1]],
    [[0, 1, 1, 0, 0, 1, 0, 1], [0, 1, 1, 0, 1, 1, 0, 1]],
]


def split_char(v):
    """8-vector -> [[a1..a4],[b1..b4]]"""
    v = list(v)
    return [v[:4], v[4:]]


def tritangent_planes(Pi1, tau, chars, dps=300):
    """Return, for each characteristic (8-vector), the plane coefficients
    (d theta_chi)(0) * Pi1^{-1} as an mpmath vector of length 4."""
    g = len(tau)
    jets = theta_jets(tau, [0] * g, ord=1, dps=dps)
    Pi1inv = nm.inv(nm.mat(Pi1))
    out = []
    for v in chars:
        cha = split_char(v)
        j = jets[TCharToIndex(cha)]
        # FLINT jet ordering for ord=1: [theta, d/dz_0, ..., d/dz_{g-1}]
        deriv = [acb_to_mpc(x) for x in j[1:g + 1]]
        plane = [sum(deriv[k] * Pi1inv[k][l] for k in range(g)) for l in range(g)]
        out.append(plane)
    return out


def quadric_from_tritangents(planes, tol_rel=None):
    """planes: 10 pairs (H_i, H'_i) of 4-vectors.  Returns the 4x4 symmetric
    quadric matrix Q = sum_i v_i sym(H_i H'_i^T)."""
    mats = []
    for (a, b) in planes:
        m = [[(a[i] * b[j] + a[j] * b[i]) / 2 for j in range(4)] for i in range(4)]
        mats.append(m)
    # 10 x 10 matrix of upper triangular parts
    X = []
    for m in mats:
        row = []
        for i in range(4):
            for j in range(i, 4):
                row.append(m[i][j])
        X.append(row)
    ker = nm.kernel(nm.mat(X))
    if len(ker) != 1:
        raise ValueError("quadric_from_tritangents: kernel dimension %d" % len(ker))
    v = ker[0]
    Q = [[sum(v[i] * mats[i][r][s] for i in range(len(mats))) for s in range(4)] for r in range(4)]
    return Q, v


def _conic_parametrization(Q, h):
    """Parametrise the conic {x : x^T Q x = 0, h.x = 0} ~ P^1.

    Returns (P, R) where x(s,t) = s*P + t*R are two independent points on the
    conic (so that x(s,t) = s*P + t*R covers the conic)."""
    # Find two (complex) points on the conic inside the plane h.x = 0.
    # Build a basis (u,v) of the plane, then solve the binary quadratic.
    # plane basis: nullspace of h (1x4) -> 3 vectors
    hrow = [h]
    basis = nm.kernel(hrow)          # 3 vectors of length 4
    u, v, w = basis[0], basis[1], basis[2]
    # x = u + s*v + t*w  (chart); quadratic form in s,t
    def qform(x, y):
        return sum(x[i] * Q[i][j] * y[j] for i in range(4) for j in range(4))
    c0 = qform(u, u)
    c1 = 2 * qform(u, v)
    c2 = 2 * qform(u, w)
    c3 = qform(v, v)
    c4 = 2 * qform(v, w)
    c5 = qform(w, w)
    # find a point: set t = 0 -> c3 s^2 + c1 s + c0 = 0
    import cmath
    coeffs = [complex(c3), complex(c1), complex(c0)]
    roots = _quadratic_roots(coeffs)
    s0 = roots[0]
    p0 = [u[k] + s0 * v[k] for k in range(4)]
    # line through p0 inside the plane: p0 + t*(alpha v + beta w); solve for a
    # second point: the conic meets the line p0 + t*d in t=0 (double? no) and
    # another root.
    d = w
    # q(p0 + t d) = t*(2 B(p0,d) + t q(d)) = 0 -> t2 = -2B(p0,d)/q(d)
    Bp0d = qform(p0, d)
    qd = qform(d, d)
    t2 = -2 * Bp0d / qd
    p1 = [p0[k] + t2 * d[k] for k in range(4)]
    # renormalise to mpmath
    P = [nm.D(x) for x in p0]
    R = [nm.D(x) for x in p1]
    return P, R


def _quadratic_roots(c):
    """Roots of c0 x^2 + c1 x + c2 (python complex)."""
    import cmath
    a, b, cc = c
    if abs(a) < 1e-30:
        return [-cc / b, -cc / b]
    disc = cmath.sqrt(b * b - 4 * a * cc)
    return [(-b + disc) / (2 * a), (-b - disc) / (2 * a)]


def _monomials3():
    out = []
    for i in range(4):
        for j in range(i, 4):
            for k in range(j, 4):
                out.append((i, j, k))
    return out


def cubic_from_quadric_and_tritangents(Q, planes, verbose=False):
    """Recover the cubic K (up to adding Q*linear and up to scale).

    Returns the list of 20 coefficients of K in the monomial basis
    x0^3, x0^2x1, ..., ordered as _monomials3().
    """
    mons = _monomials3()          # 20 monomials of degree 3 in 4 variables
    mons2 = [(i, j) for i in range(4) for j in range(i, 4)]

    def eval_mono(m, x):
        return x[m[0]] * x[m[1]] * x[m[2]]

    # --- 1. restriction of monomials to a parametrised conic, as binary sextics
    # x(s,t) = P + s*R  (affine chart; the point s=infinity is handled by using
    # a generic line not through P... we use x = P + s R and also check degree)
    rows = []
    for (a, b) in planes:
        H = [(a[i] + b[i]) / 2 for i in range(4)]     # any plane in the pencil? no
        # use plane a (either one is a tritangent plane)
        h = a
        P, R = _conic_parametrization(Q, h)
        # binary sextic coefficients: coeff of s^j, j=0..6
        def sextic(vec):
            # restrict the linear form? no: restrict cubic monomials
            pass
        # For each cubic monomial, compute the 7 coefficients of s^j
        M = []
        for m in mons:
            coeff = [0] * 7
            # (P + sR)^m : product of three linear forms in s
            factors = []
            for idx in m:
                factors.append([P[idx], R[idx]])   # c0 + c1 s
            poly = [1]
            for f in factors:
                new = [0] * (len(poly) + 1)
                for d, cf in enumerate(poly):
                    new[d] += cf * f[0]
                    new[d + 1] += cf * f[1]
                poly = new
            M.append(poly)                       # length 4 -> degree 3, but we
            # want degree 6: because x(s,t) is linear in s, a cubic gives degree 3.
        # Oops: a line in the plane meets the conic in 2 points; we need a
        # *parametrisation* of the conic by P^1, i.e. x(s,t) quadratic in (s,t).
        rows.append(None)
    raise NotImplementedError


def conic_parametrization_quadratic(Q, h):
    """Return a 4x3 matrix C such that x(s,t) = C * (s^2, s t, t^2) parametrises
    the conic Q cap {h.x=0}."""
    basis = nm.kernel([h])       # 3 vectors spanning the plane
    u, v, w = basis

    def qf(x, y):
        return sum(x[i] * Q[i][j] * y[j] for i in range(4) for j in range(4))

    # x(s,t) = s^2*A + s t*B + t^2*C  with A,B,C in the plane.  We need the
    # quadratic form to vanish identically; solve for A,B,C up to the pencil.
    # Standard construction: pick a point P on the conic, then the conic is
    # {P + s*L + s^2*M} ... simpler: use the rational parametrisation from a
    # known point P: lines through P meet the conic in P and another point.
    P = _point_on_conic(Q, h)
    # direction vectors spanning the plane's directions at P
    # any line through P: P + t*D with D in the plane (h.D = 0)
    # the second intersection is P + t2 D with t2 = -2 B(P,D)/q(D)
    # choose D = alpha*u + beta*v, then t2 is rational in (alpha,beta) ->
    # x = P + (-2B(P,D)/q(D)) D is quadratic in (alpha,beta).
    # We build the parametrisation symbolically in (alpha,beta) = (s,t).
    # x(s,t) = P + (-2 B(P, s u + t v)/q(su+tv)) (s u + t v)
    # Multiply through by q(su+tv) to get polynomial coordinates of degree 3;
    # that is a degree-3 (not 2) map P^1 -> P^3.  To get the standard conic
    # parametrisation we instead use the projection from P: the conic is
    # isomorphic to P^1 via lines through P, and coordinates are quadratic.
    # Indeed: x(s,t) = P * q(D) - 2 B(P,D) D, homogeneous of degree 2 in (s,t).
    A = [[0] * 3 for _ in range(4)]     # coefficients of s^2, st, t^2
    # D = s u + t v
    # q(D) = s^2 q(u) + 2 s t B(u,v) + t^2 q(v)
    qu = qf(u, u)
    quv = qf(u, v)
    qv = qf(v, v)
    BPu = qf(P, u)
    BPv = qf(P, v)
    # B(P,D) = s BPu + t BPv
    # x = P*q(D) - 2 B(P,D)*D
    # s^2 coefficient: P*qu - 2*BPu*u
    # st coefficient: P*(2quv) - 2*(BPu*v + BPv*u)
    # t^2 coefficient: P*qv - 2*BPv*v
    for k in range(4):
        A[k][0] = P[k] * qu - 2 * BPu * u[k]
        A[k][1] = P[k] * 2 * quv - 2 * (BPu * v[k] + BPv * u[k])
        A[k][2] = P[k] * qv - 2 * BPv * v[k]
    return A


def _point_on_conic(Q, h):
    """Find a point on the conic Q cap {h.x = 0}."""
    basis = nm.kernel([h])
    u, v, w = basis

    def qf(x, y):
        return sum(x[i] * Q[i][j] * y[j] for i in range(4) for j in range(4))

    c0 = qf(u, u)
    c1 = 2 * qf(u, v)
    c2 = qf(v, v)
    # solve c0 + c1 s + c2 s^2 = 0 with a quadratic formula in mpmath
    disc = mpmath.sqrt(c1 * c1 - 4 * c0 * c2)
    s = (-c1 + disc) / (2 * c2)
    return [u[k] + s * v[k] for k in range(4)]
