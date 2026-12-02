"""odd_step4.py -- Cosset-Robert Alg. 4.3 (ell,ell,ell,ell)-isogeny step, genus g = 4, ell = 3.

Input : a level-n theta null point of a 4-dimensional ppav (n = 4 -> 256 values,
        Q[b] = Theta[0; b/n](0, tau/n), b a base-n code), and the theta coordinates
        of the affine lifts of e_1..e_4 and of the pairwise sums e_i+e_j
        (10 points, arbitrary projective representatives).
Output: the level-n theta null point of B = A/K, K = <e_1,..,e_4> maximally isotropic.

Formula (C-R Prop 4.1 / eq. (6), r = 4 because ell = 3 is not a sum of two squares):

    theta^B_k(0) theta^B_0(0)^3 = sum_{(t_1..t_4) in K^4, (t_1..t_4)F = 0}
                                     theta^A_{j_1}(t_1)...theta^A_{j_4}(t_4),
    j = (k,0,0,0) F^{-1} in (Z/n)^4,   F^t F = 3 I_4.

The sum has ell^{r g/2} = 3^8 = 6561 terms and there are n^g = 256 outputs.

SCALE BOOKKEEPING (genus-independent, the trap): Koizumi's differential addition is
quartic in the lifts, so theta(z_t) = lam^{E_t} v_t with
    E_{x+y} = 2 E_x + 2 E_y - E_{x-y},        E_0 = 0,   E_{2p} = 4 E_p,
hence  lam^{3 E_p} = theta_{-b}(z_p) / theta_b(2 z_p)  =:  alpha_p = lam_p^3
for each of the 10 generators.  C-R Lemma 4.2 then forces every monomial in the sum
to carry lam to a power divisible by 3 (checked: `bad_expo`).
"""

import itertools

import numpy as np

from thetacore import Idx


def default_F(ell=3):
    """4x4 integer matrix with F^t F = ell I (left multiplication by i+j+k for ell=3)."""
    return [[0, -1, -1, -1],
            [1, 0, -1, 1],
            [1, 1, 0, -1],
            [1, -1, 1, 0]]


# --------------------------------------------------------------- theta series (g=4)
def theta4(tau, z=None, N=2):
    """256 level-4 theta values theta_b(z) = Theta[0;b/4](z, tau/4).

    Uses m = r + 4n (r = m mod 4): the n-series converges like exp(-4 pi lam n^2),
    and the r-sum is a 4-dimensional DFT over (Z/4)^4.
    """
    tau = np.array(tau, dtype=complex)
    z = np.zeros(4, dtype=complex) if z is None else np.array(z, dtype=complex)
    I = Idx(4, 4)
    digs = np.array([I.digits(b) for b in range(256)])          # (256,4)
    ns = np.array(list(itertools.product(range(-N, N + 1), repeat=4)), dtype=float)
    out = np.zeros(256, dtype=complex)
    for r in digs:
        M = r[None, :] + 4.0 * ns
        q = np.einsum("ni,ij,nj->n", M, tau / 4.0, M)
        lin = M @ z
        A = np.sum(np.exp(1j * np.pi * q + 2j * np.pi * lin))
        out += A * np.exp(2j * np.pi * (digs @ r) / 4.0)
    return out


# --------------------------------------------------------------- differential addition
def diff_add4(vx, vy, vxmy, null, F, n=4, g=4, nchar=16, njs=2):
    """theta(x+y) from exact affine lifts at x, y, x-y (C-R eq. (4), g=4, n=4).

    Unknowns u_c = theta_c(x+y); the row of the system for (i,j,chi) is supported
    on the coset i + 2(Z/4)^4, so i must run over representatives of (Z/4)^4/(2Z)^4
    (16 values) to reach rank n^g = 256.

      sum_c u_c chi(c-i) th_{j+c-i}(x-y) = RHS(i,j,chi)
    """
    I = Idx(n, g)
    masks = list(range(2 ** g))
    tvals = [I.from_digits([(n // 2) * d for d in Idx(2, g).digits(u)]) for u in masks]

    def quad(A, B, i, j, chi):
        s = 0
        for tm, t in zip(masks, tvals):
            sg = -1 if (bin(chi & tm).count("1") & 1) else 1
            s += sg * A[I.add(i, t)] * B[I.add(j, t)]
        return s

    rows, rhs = [], []
    sc_null = np.median(np.abs(null)) if np.median(np.abs(null)) > 0 else max(abs(x) for x in null)
    Dmin = 1e-8 * sc_null ** 2
    reps = [I.from_digits([(k >> d) & 1 for d in range(g)]) for k in range(2 ** g)]
    for i in reps:
        for jj in range(njs):
            j = jj
            for chi in range(nchar):
                row = np.zeros(I.size, dtype=complex)
                for tm, t in zip(masks, tvals):
                    sg = -1 if (bin(chi & tm).count("1") & 1) else 1
                    row[I.add(i, t)] += sg * vxmy[I.add(j, t)]
                m = 0
                k = I.sub(I.sub(I.sub(I.add(m, m), i), j), 0)
                l = I.sub(I.sub(I.add(m, m), I.add(I.add(i, j), k)), 0)
                ip, jp, kp, lp = I.sub(m, i), I.sub(m, j), I.sub(m, k), I.sub(m, l)
                D = quad(null, null, k, l, chi)
                if abs(D) < Dmin:
                    continue
                a = quad(vy, vy, I.neg(ip), jp, chi)
                b = quad(vx, vx, kp, lp, chi)
                rows.append(row)
                rhs.append(a * b / D)
    A = np.array(rows)
    b = np.array(rhs)
    # row scaling (the equations are homogeneous of different magnitudes)
    sc = np.abs(A).max(axis=1)
    sc[sc == 0] = 1.0
    A = A / sc[:, None]
    b = b / sc
    keep = np.abs(b) < 1e8 * np.median(np.abs(b[np.abs(b) > 0]))
    A, b = A[keep], b[keep]
    sol, res, rank, sv = np.linalg.lstsq(A, b, rcond=1e-14)
    if rank < I.size:
        raise ArithmeticError("diff_add4: rank %d < %d" % (rank, I.size))
    return sol



# --------------------------------------------------------------- the step
def cr_isogeny_g4(null, lifts, Fmat=None, ell=3, n=4, g=4, verbose=False,
                  full_kernel=None):
    """C-R Alg 4.3 for g=4, ell=3, level n=4.

    null  : level-4 null point (256 values)
    lifts : dict coords (tuple of 4 ints in Z/3) -> vector, for the 4 generators
            (unit vectors) and the 6 pairwise sums.
    """
    Fmat = default_F(ell) if Fmat is None else Fmat
    I = Idx(n, g)
    L = {}
    E = {}
    # 10 generators: units and pairwise sums, with unit exponent vectors
    units = {}
    idx = 0
    for i in range(g):
        c = [0] * g
        c[i] = 1
        units[tuple(c)] = idx
        idx += 1
    for i in range(g):
        for j in range(i + 1, g):
            c = [0] * g
            c[i] = c[j] = 1
            units[tuple(c)] = idx
            idx += 1
    zero = tuple([0] * g)
    L[zero] = np.array(null, dtype=complex)
    E[zero] = tuple([0] * len(units))
    for c, e in units.items():
        L[c] = np.array(lifts[c], dtype=complex)
        v = [0] * len(units)
        v[e] = 1
        E[c] = tuple(v)

    def add3(p, q):
        return tuple((p[i] + q[i]) % ell for i in range(g))

    def sub3(p, q):
        return tuple((p[i] - q[i]) % ell for i in range(g))

    # ---------------- fill in all ell^g = 81 kernel points
    if full_kernel is not None:
        # formula-only test path: all kernel values supplied (e.g. from theta series).
        # ALL exponents must then be zero (the values are the canonical lifts).
        for c, v in full_kernel.items():
            L[c] = np.array(v, dtype=complex)
            E[c] = tuple([0] * len(units))
    it = 0
    while len(L) < ell ** g:
        it += 1
        if it > 200:
            raise ArithmeticError("could not generate the kernel group (%d points)" % len(L))
        progressed = False
        for p in list(L.keys()):
            for q in list(L.keys()):
                s = add3(p, q)
                if s in L:
                    continue
                m = sub3(p, q)
                if m not in L:
                    continue
                v = diff_add4(L[p], L[q], L[m], null, None, n=n, g=g)
                L[s] = v
                E[s] = tuple(2 * E[p][k] + 2 * E[q][k] - E[m][k] for k in range(len(units)))
                progressed = True
                break
            if progressed:
                break
        if not progressed:
            raise ArithmeticError("stuck with %d points" % len(L))
    if verbose:
        print("   kernel group generated (%d points)" % len(L))

    # ---------------- alpha_p = lam_p^ell for the 10 generators
    perm = [I.neg(b) for b in range(I.size)]
    alpha = {}
    for c, e in units.items():
        two = add3(c, c)                    # 2p = -p
        if full_kernel is not None:
            alpha[c] = 1.0 + 0j
            continue
        v2 = L[two]
        v1 = L[c]
        rat = None
        for b in range(I.size):
            if abs(v2[b]) < 1e-14:
                continue
            r = v1[perm[b]] / v2[b]
            if rat is None:
                rat = r
            elif abs(rat - r) > 1e-5 * max(1.0, abs(r)):
                raise ArithmeticError("inconsistent lambda at %r (%r vs %r)" % (c, rat, r))
        alpha[c] = rat
    if verbose:
        print("   alpha (lam^3) for the 10 generators:", ["%.6f" % abs(alpha[c]) for c in units])

    # ---------------- the change-of-level sum (C-R eq. (6))
    ellinv = pow(ell % n, -1, n)
    jcoef = [(Fmat[l][0] * ellinv) % n for l in range(4)]
    perms = []
    for jc in jcoef:
        g_ = np.zeros(I.size, dtype=np.int64)
        for k in range(I.size):
            kd = I.digits(k)
            jj = I.from_digits([(jc * d) % n for d in kd])
            g_[k] = jj
        perms.append(g_)
    ker = kernel_of_F(Fmat, ell, g)
    if verbose:
        print("   change-of-level sum: %d terms x %d outputs" % (len(ker), I.size))
    acc = np.zeros(I.size, dtype=complex)
    bad = 0
    order_keys = list(units.keys())
    for t in ker:
        Esum = [0] * len(units)
        vec = np.ones(I.size, dtype=complex)
        for l in range(4):
            c = t[l]
            v = L[c]
            vec = vec * v[perms[l]]
            e = E[c]
            for k in range(len(units)):
                Esum[k] += e[k]
        if any(x % ell for x in Esum):
            bad += 1
            continue
        corr = 1.0 + 0j
        for k in range(len(units)):
            w = Esum[k] // ell
            if w:
                corr *= alpha[order_keys[k]] ** w
        acc += corr * vec
    return dict(null=acc, alpha=alpha, bad_expo=bad, nker=len(ker))


# --------------------------------------------------------------- kernel of F
def kernel_of_F(F, ell, g):
    """All tuples (t_1..t_4) in K^4 with (t_1..t_4)F = 0, K = (Z/ell)^g."""
    out = []
    for flat in itertools.product(range(ell), repeat=g * 4):
        x = [flat[i * g:(i + 1) * g] for i in range(4)]
        ok = True
        for j in range(4):
            for a in range(g):
                if sum(x[i][a] * F[i][j] for i in range(4)) % ell:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            out.append(tuple(tuple(xx) for xx in x))
    return out
