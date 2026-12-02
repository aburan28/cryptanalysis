"""cr_step.py -- Cosset-Robert Algorithm 4.3: (ell,ell)-isogeny step in theta coordinates.

Given a ppav A (dim 2) by its level-n theta null point and a maximal isotropic
kernel K = <e1,e2> in A[ell] by the theta coordinates of the affine lifts of
e1, e2, e1+e2 (arbitrary projective representatives), compute the level-n theta
null point of B = A/K.

SCALE BOOKKEEPING (this is the subtle part).  Write theta(z_t) = lam^{E_t} v_t,
where v_t are the vectors we compute (with arbitrary representatives) and
lam = (l1,l2,l12) the unknown projective factors.  Koizumi's differential
addition (C-R eq. (4)) is *quartic* in the input lifts:

   [sum chi th_{i+t}(x+y) th_{j+t}(x-y)] [sum chi th_{k+t}(0) th_{l+t}(0)]
 = [sum chi th_{-i'+t}(y) th_{j'+t}(y)] [sum chi th_{k'+t}(x) th_{l'+t}(x)]

so the solved lift of x+y satisfies  E_{x+y} = 2 E_x + 2 E_y - E_{x-y}
(and E_0 = 0).  Consequently E_{2p} = 4 E_p, and since 2p = -p (ell = 3) and
th_b(-z) = th_{-b}(z):

      lam^{3 E_p} = perm(v_p) / v_{2p}      =>   alpha_i = lam_i^ell = that ratio.

C-R Lemma 4.2 then guarantees that every monomial appearing in the level-change
sum (eq. (6)) carries lam to a power divisible by ell.  We assert this.
"""

from thetacore import Idx, diff_add


def default_F(ell=3):
    """4x4 integer matrix with F^t F = ell * I  (left mult. by i+j+k for ell=3)."""
    if ell != 3:
        raise NotImplementedError
    return [[0, -1, -1, -1],
            [1, 0, -1, 1],
            [1, 1, 0, -1],
            [1, -1, 1, 0]]


def paper_F():
    """The matrix used in C-R Example 4.4."""
    return [[0, 1, 1, 1],
            [-1, 0, -1, 1],
            [-1, 1, 0, -1],
            [-1, -1, 1, 0]]


def kernel_of_F(F, ell, g):
    """All tuples (t1,..,t4) in K^4 with (t1,..,t4)F = 0, K = (Z/ell)^g.

    t_i are given by their coordinate vectors mod ell.
    """
    import itertools
    r = 4
    out = []
    for flat in itertools.product(range(ell), repeat=g * r):
        x = [flat[i * g:(i + 1) * g] for i in range(r)]
        ok = True
        for j in range(r):
            for a in range(g):
                if sum(x[i][a] * F[i][j] for i in range(r)) % ell:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            out.append(tuple(tuple(xx) for xx in x))
    return out


def cr_isogeny(null, lifts, n, F, ell=3, field=None, verbose=False,
               strict=True, strict_alpha=True, normalize=True):
    """Cosset-Robert Alg. 4.3.

    null  : level-n theta null point (list of length n^g)
    lifts : dict (a,b) -> vector for (1,0), (0,1), (1,1)  (arbitrary scales)
    F     : 4x4 integer matrix, F^t F = ell * I
    strict: raise if a monomial exponent is not divisible by ell (should not happen)
    """
    import math
    g = int(round(math.log(len(null), n)))
    I = Idx(n, g)

    def pt(a, b):
        return (a % ell, b % ell)

    # ---------------- normalise inputs (the algorithm is homogeneous; this keeps
    # the floating point conditioning sane when null points carry a large scale)
    def _norm(v):
        if getattr(field, "p", None):
            i0 = next((i for i, x in enumerate(v) if int(x) % field.p), None)
            if i0 is None:
                return list(v)
            inv = field.inv(v[i0])
            return [field.mul(x, inv) for x in v]
        m = max(abs(x) for x in v)
        return [x / m for x in v] if m else list(v)

    if normalize:
        null = _norm(null)
        lifts = {k: _norm(v) for k, v in lifts.items()}

    # ---------------- fill the kernel points, tracking E in Z^3
    L = {(0, 0): (list(null), (0, 0, 0))}
    L[(1, 0)] = (list(lifts[(1, 0)]), (1, 0, 0))
    L[(0, 1)] = (list(lifts[(0, 1)]), (0, 1, 0))
    L[(1, 1)] = (list(lifts[(1, 1)]), (0, 0, 1))

    def addpts(p, q, pminusq):
        s = pt(p[0] + q[0], p[1] + q[1])
        m = pt(pminusq[0], pminusq[1])
        if s in L:
            return s
        assert m in L, (p, q, pminusq)
        vp, ep = L[p]
        vq, eq = L[q]
        vm, em = L[m]
        v = diff_add(vp, vq, vm, null, n, field)
        e = tuple(2 * ep[i] + 2 * eq[i] - em[i] for i in range(3))
        L[s] = (v, e)
        return s

    e1, e2 = (1, 0), (0, 1)
    two1 = addpts(e1, e1, (0, 0))
    two2 = addpts(e2, e2, (0, 0))
    two12 = addpts((1, 1), (1, 1), (0, 0))
    # e1 - e2 = e1 + (-e2),  -e2 = 2e2
    m12 = addpts(e1, two2, (1, 1))
    # e1 + 2e2 = (e1+e2) + e2  : (1,2)   needs (e1+e2) - e2 = e1
    addpts((1, 1), e2, e1)
    # 2e1 + e2 = (e1+e2) + e1  : (2,1)   needs e2
    addpts((1, 1), e1, e2)
    # 2e1 + 2e2 = (2,1) + e2   needs (2,0)
    addpts(two1, e2, (2, 0))
    # (1,2) + e1 = (2,2)        needs (1,2)-(1,0) = (0,2)
    addpts((1, 2), e1, (0, 2))
    assert len(L) == ell * ell, (len(L), sorted(L))
    if verbose:
        print("   kernel points:", sorted(L))

    # ---------------- alpha_i = lam_i^ell
    def alpha_from(p, two_p):
        v2, e2_ = L[two_p]
        v1, e1_ = L[p]
        perm = [I.neg(i) for i in range(I.size)]
        # lam^{E(2p)} v2 = lam^{E(p)} perm(v1), E(2p) = 4 E(p)
        # => lam^{3 E(p)} = perm(v1)/v2 ;  E(p) is a unit vector, so this is alpha
        scal = None
        for i in range(I.size):
            if field.is_zero(v2[i]):
                continue
            r = field.mul(v1[perm[i]], field.inv(v2[i]))
            if scal is None:
                scal = r
            elif not _close(field, scal, r):
                if strict_alpha:
                    raise ArithmeticError("inconsistent lambda at %d: %r vs %r" % (i, scal, r))
                break
        return scal

    alpha = {}
    for p, name in [((1, 0), "1"), ((0, 1), "2"), ((1, 1), "12")]:
        alpha[name] = alpha_from(p, pt(2 * p[0], 2 * p[1]))
    if verbose:
        print("   lambda^ell:", alpha)

    # ---------------- change of level, C-R eq. (6)
    ker = kernel_of_F(F, ell, g)
    ellinv = pow(ell % n, -1, n)
    jcoef = [(F[l][0] * ellinv) % n for l in range(4)]      # j_l = jcoef[l]*k
    out = []
    bad_expo = 0
    for k in I.all():
        kd = I.digits(k)
        jl = [I.from_digits([(jc * d) % n for d in kd]) for jc in jcoef]
        acc = field.zero()
        for t in ker:
            E = [0, 0, 0]
            val = field.one()
            for l in range(4):
                v, e = L[t[l]]
                for q in range(3):
                    E[q] += e[q]
                val = field.mul(val, v[jl[l]])
            if any(x % ell for x in E):
                bad_expo += 1
                if strict:
                    raise ArithmeticError("monomial exponent %r not divisible by %d" % (E, ell))
                continue
            w = [x // ell for x in E]
            corr = field.mul(_pow(field, alpha["1"], w[0]),
                             field.mul(_pow(field, alpha["2"], w[1]),
                                       _pow(field, alpha["12"], w[2])))
            acc = field.add(acc, field.mul(val, corr))
        out.append(acc)
    return dict(null=out, alpha=alpha, lifted=L, nker=len(ker), bad_expo=bad_expo)


def _pow(field, x, e):
    """x^e for e in Z (supports negative e)."""
    if e < 0:
        return _pow(field, field.inv(x), -e)
    r = field.one()
    b = x
    while e:
        if e & 1:
            r = field.mul(r, b)
        b = field.mul(b, b)
        e >>= 1
    return r


def _close(field, a, b, tol=1e-7):
    if getattr(field, "p", None):
        return (a - b) % field.p == 0
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))
