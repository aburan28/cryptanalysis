"""Port of the core of reconstruction.m: ComputeBitangents and ComputeCurve.

Conventions (Magma): matrices act on the right, v*M; NumericalKernel/Kernel
of a matrix is the *left* kernel {v : v*A = 0}, returned with one basis
vector per row.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath
import numeric as nm
import poly
from g4theta import TCharToIndex, even_chars, acb_to_mpc


def left_kernel(A, rel=mpmath.mpf("1e-40")):
    """Basis of {v : v*A = 0}, as a list of row vectors.

    The rows of A are normalised to unit norm first, so that the global
    relative tolerance of the RREF is meaningful for badly scaled matrices
    (row scaling does not change the left kernel).
    """
    M = nm.mat(A)
    rows = []
    for row in M:
        sc = max(abs(x) for x in row) if row else mpmath.mpf(0)
        rows.append([x / sc for x in row] if sc > 0 else row)
    return nm.kernel(nm.transpose(rows), rel=rel)


def _matmul(A, B):
    return nm.mul(nm.mat(A), nm.mat(B))


# ------------------------------------------------------------------ bitangents

def moduli_from_theta(thetas):
    """Magma ModuliFromTheta.  thetas: length-65 list, 1-based Magma indexing
    emulated with thetas[i] = value at TCharToIndex i (0 unused)."""
    I = mpmath.mpc(0, 1)

    def g(i):
        return thetas[i]

    a1 = I * g(33) * g(5) / (g(40) * g(12))
    a2 = I * g(21) * g(49) / (g(28) * g(56))
    a3 = I * g(7) * g(35) / (g(14) * g(42))
    ap1 = I * g(5) * g(54) / (g(27) * g(40))
    ap2 = I * g(49) * g(2) / (g(47) * g(28))
    ap3 = I * g(35) * g(16) / (g(61) * g(14))
    as1 = -g(54) * g(33) / (g(12) * g(27))
    as2 = g(2) * g(21) / (g(56) * g(47))
    as3 = g(16) * g(7) / (g(42) * g(61))
    return [a1, a2, a3, ap1, ap2, ap3, as1, as2, as3]


def riemann_model_from_moduli(mods):
    """Magma RiemannModelFromModuli; returns (quartic, u0, u1, u2) as
    trivariate polynomial dicts (variables t0,t1,t2)."""
    a1, a2, a3, ap1, ap2, ap3, as1, as2, as3 = mods
    k = 1
    kp = 1
    M = [[1, 1, 1],
         [k * a1, k * a2, k * a3],
         [kp * ap1, kp * ap2, kp * ap3]]
    Mb = [[1, 1, 1],
          [1 / a1, 1 / a2, 1 / a3],
          [1 / ap1, 1 / ap2, 1 / ap3]]
    U = nm.scale(nm.mul(nm.inv(Mb), M), -1)
    x1 = poly.var(0, 3)
    x2 = poly.var(1, 3)
    x3 = poly.var(2, 3)
    u = []
    for i in range(3):
        u.append(poly.linear([U[i][0], U[i][1], U[i][2]]))
    u0, u1, u2 = u
    A = poly.padd(poly.pmul(x1, u0), poly.pmul(x2, u1))
    A = poly.psub(A, poly.pmul(x3, u2))
    quartic = poly.psub(poly.pmul(A, A), poly.pscale(poly.pmul(poly.pmul(x1, u0), poly.pmul(x2, u1)), 4))
    return quartic, u0, u1, u2


def _lin3(f):
    """Coefficients of a linear form in (t0,t1,t2)."""
    return [f.get((1, 0, 0), 0), f.get((0, 1, 0), 0), f.get((0, 0, 1), 0)]


def compute_bitangents(g3thetas):
    """Magma ComputeBitangents.  g3thetas: length-65 list (1-based, 0 unused)."""
    return bitangents_from_moduli(moduli_from_theta(g3thetas))


def bitangents_from_moduli(mods):
    """The 28 Aronhold-Weber bitangents of the plane quartic determined by the
    nine moduli (paper, eq. (2.4)):
        y0, y1, y2, y0+y1+y2,
        a_i0 y0 + a_i1 y1 + a_i2 y2          (i = 1,2,3)
        u0, u1, u2,
        y0+y1+u2, y0+y2+u1, y1+y2+u0,
        u0/a_i0 + k(a_i1 y1 + a_i2 y2),
        u1/a_i1 + k(a_i0 y0 + a_i2 y2),
        u2/a_i2 + k(a_i0 y0 + a_i1 y1),
        u0/(1-k a_i1 a_i2) + u1/(1-k a_i0 a_i2) + u2/(1-k a_i0 a_i1),
        u0/(a_i0(1-k a_i1 a_i2)) + u1/(a_i1(1-k a_i0 a_i2))
            + u2/(a_i2(1-k a_i0 a_i1)),
    with k_i = 1 for the Weber moduli.  a(i,j) = mods_mat[i][j]
    (i = 1..3 bitangent index, j = 0..2 coordinate); the transposed indexing
    fails the tangency oracle test_bitangents_g3.sage.
    """
    mods_mat = [[mods[0], mods[1], mods[2]],
                [mods[3], mods[4], mods[5]],
                [mods[6], mods[7], mods[8]]]
    bitangents = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]]
    bitangents += [row[:] for row in mods_mat]
    quartic, u0, u1, u2 = riemann_model_from_moduli(mods)
    bitangents += [_lin3(u0), _lin3(u1), _lin3(u2)]
    t0 = poly.var(0, 3)
    t1 = poly.var(1, 3)
    t2 = poly.var(2, 3)
    for f in [poly.padd(poly.padd(t0, t1), u2),
              poly.padd(poly.padd(t0, u1), t2),
              poly.padd(poly.padd(u0, t1), t2)]:
        bitangents.append(_lin3(f))
    ks = [1, 1, 1]

    def a(i, j):
        return mods_mat[i][j]

    for i in range(3):      # (3)
        new = poly.pscale(u0, 1 / a(i, 0))
        add = poly.pscale(poly.linear([0, a(i, 1), a(i, 2)]), ks[i])
        bitangents.append(_lin3(poly.padd(new, add)))
    for i in range(3):      # (4)
        new = poly.pscale(u1, 1 / a(i, 1))
        add = poly.pscale(poly.linear([a(i, 0), 0, a(i, 2)]), ks[i])
        bitangents.append(_lin3(poly.padd(new, add)))
    for i in range(3):      # (5)
        new = poly.pscale(u2, 1 / a(i, 2))
        add = poly.pscale(poly.linear([a(i, 0), a(i, 1), 0]), ks[i])
        bitangents.append(_lin3(poly.padd(new, add)))
    for i in range(3):      # (6)  (Aronhold-Weber alpha_67 family)
        d0 = 1 - ks[i] * a(i, 1) * a(i, 2)
        d1 = 1 - ks[i] * a(i, 0) * a(i, 2)
        d2 = 1 - ks[i] * a(i, 0) * a(i, 1)
        new = poly.pscale(u0, 1 / d0)
        new = poly.padd(new, poly.pscale(u1, 1 / d1))
        new = poly.padd(new, poly.pscale(u2, 1 / d2))
        bitangents.append(_lin3(new))
    for i in range(3):      # (7)
        d0 = a(i, 0) * (1 - ks[i] * a(i, 1) * a(i, 2))
        d1 = a(i, 1) * (1 - ks[i] * a(i, 0) * a(i, 2))
        d2 = a(i, 2) * (1 - ks[i] * a(i, 0) * a(i, 1))
        new = poly.pscale(u0, 1 / d0)
        new = poly.padd(new, poly.pscale(u1, 1 / d1))
        new = poly.padd(new, poly.pscale(u2, 1 / d2))
        bitangents.append(_lin3(new))
    return bitangents


def compute_curve(bitangents, tritangents, rel=mpmath.mpf("1e-25")):
    """Magma ComputeCurve (method "Cayley").

    bitangents: list of 10 linear forms (3 coefficients each)
    tritangents: list of 10 pairs (H_i, H'_i) of 4-vectors.
    Returns (quadric, cubic) as 4-variable polynomial dicts.
    """
    r = len(tritangents)
    mats1new = []
    for (a, b) in tritangents:
        m = [[(a[i] * b[j] + a[j] * b[i]) / 2 for j in range(4)] for i in range(4)]
        mats1new.append(m)
    # mats1newx: the r quadrics as polynomials
    mats1newx = []
    for m in mats1new:
        f = {}
        for i in range(4):
            for j in range(4):
                key = [0, 0, 0, 0]
                key[i] += 1
                key[j] += 1
                f[tuple(key)] = f.get(tuple(key), 0) + m[i][j]
        mats1newx.append(f)
    Xnew = [[m[i][j] for i in range(4) for j in range(i, 4)] for m in mats1new]
    Xnewsym = [[m[i][j] for i in range(4) for j in range(4)] for m in mats1new]
    vi = left_kernel(Xnew, rel=rel)
    mons2 = poly.monomials_degree(3, 2)      # 6 monomials in 3 variables
    mons2 = [tuple(m) for m in mons2]
    fs = [poly.linear(b) for b in bitangents]
    fsq_mat = []
    for f in fs:
        f2 = poly.pmul(f, f)
        fsq_mat.append([f2.get(m, 0) for m in mons2])
    si = left_kernel(fsq_mat, rel=rel)
    # N = HorizontalJoin([diag(vi[i]) * fsq_mat])
    N = []
    for i, row in enumerate(fsq_mat):
        N.append([vi[k][i] * row[j] for k in range(len(vi)) for j in range(len(mons2))])
    gammaiinv = left_kernel(N, rel=rel)
    if len(gammaiinv) != 1:
        raise ValueError("compute_curve: gammaiinv has %d rows (expected 1)" % len(gammaiinv))
    U, S, V = nm.svd(nm.mat(Xnew))
    Upart = [U[i][:10] for i in range(7)]
    # phi = Upart * diag(gammaiinv[0]) * fsq_mat
    diag = gammaiinv[0]
    phi = [[sum(Upart[i][k] * diag[k] * fsq_mat[k][j] for k in range(len(fsq_mat)))
            for j in range(len(mons2))] for i in range(7)]
    Qpre = left_kernel(phi, rel=rel)
    if len(Qpre) != 1:
        raise ValueError("compute_curve: Qpre dim %d" % len(Qpre))
    Qpre1 = [sum(Qpre[0][k] * Upart[k][j] for k in range(7)) for j in range(len(Upart[0]))]
    Qnew = [[sum(Qpre1[i] * mats1new[i][r][s] for i in range(len(mats1new)))
             for s in range(4)] for r in range(4)]
    dualelt = [sum(mats1newx[k].get(m, 0) * Upart[i][k] for k in range(len(mats1new)))
               for i, m in enumerate(mons2)]
    # careful: dualelt[j] = sum_i mats1newx_i * Upart[j][i]
    dualelt = [sum(Upart[j][k] * 0 for k in range(0)) for j in range(7)]
    # mats1newx are polynomials; dualelt_j = sum_k Upart[j][k] * mats1newx_k
    dualelt = []
    for j in range(7):
        f = {}
        for k in range(len(mats1newx)):
            f = poly.padd(f, poly.pscale(mats1newx[k], Upart[j][k]))
        dualelt.append(f)
    # VCeta
    VCeta = [[mats1new[i][a][b] for i in range(len(mats1new))]
             for a in range(4) for b in range(a, 4)]
    VCetaperp = left_kernel(VCeta, rel=rel)
    if len(VCetaperp) < 2:
        raise ValueError("compute_curve: VCetaperp dim %d" % len(VCetaperp))
    perpmats = []
    for v in VCetaperp:
        m = [[mpmath.mpc(0) for _ in range(4)] for _ in range(4)]
        cnt = 0
        for i in range(4):
            for j in range(i, 4):
                m[i][j] = v[cnt]
                m[j][i] = v[cnt]
                cnt += 1
        perpmats.append(m)
    Qsharp = nm.inv(nm.add(nm.inv(perpmats[0]), nm.inv(perpmats[1])))
    # cond = Upart * Xnewsym * vec(Qsharp)
    cond = [sum(Upart[i][k] * sum(Xnewsym[k][t] * Qsharp[t // 4][t % 4] for t in range(16))
                for k in range(len(Xnewsym))) for i in range(7)]
    phiext = [phi[i] + [cond[i]] for i in range(7)]
    phiTinv = nm.transpose(nm.inv(phiext))
    # phiL = dualelt * phiTinv  -> vector of 7 polynomials
    phiL = []
    for j in range(7):
        f = {}
        for k in range(7):
            f = poly.padd(f, poly.pscale(dualelt[k], phiTinv[j][k]))
        phiL.append(f)
    qdual = [[mpmath.mpc(0) for _ in range(3)] for _ in range(3)]
    cnt = 0
    for i in range(3):
        for j in range(i, 3):
            qdual[i][j] = 1
            qdual[j][i] = 1
            cnt += 1
    # rebuild using the polynomial entries
    qdual = [[None] * 3 for _ in range(3)]
    cnt = 0
    for i in range(3):
        for j in range(i, 3):
            qdual[i][j] = phiL[cnt]
            qdual[j][i] = phiL[cnt]
            cnt += 1
    # determinant of a 3x3 matrix of polynomials
    d1 = poly.psub(poly.pmul(qdual[1][1], qdual[2][2]), poly.pmul(qdual[1][2], qdual[2][1]))
    d2 = poly.psub(poly.pmul(qdual[1][0], qdual[2][2]), poly.pmul(qdual[1][2], qdual[2][0]))
    d3 = poly.psub(poly.pmul(qdual[1][0], qdual[2][1]), poly.pmul(qdual[1][1], qdual[2][0]))
    detqdual = poly.padd(poly.padd(poly.pmul(qdual[0][0], d1),
                                   poly.pscale(poly.pmul(qdual[0][1], d2), -1)),
                         poly.pmul(qdual[0][2], d3))
    cubic = poly.homog_sqrt(detqdual, n=4)
    quadric = {}
    for i in range(4):
        for j in range(4):
            key = [0, 0, 0, 0]
            key[i] += 1
            key[j] += 1
            quadric[tuple(key)] = quadric.get(tuple(key), 0) + Qnew[i][j]
    return quadric, cubic
