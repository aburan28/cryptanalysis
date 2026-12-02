"""fp_exact.py -- exact F_p linear algebra and the genus-4 (3,3,3,3)-step over F_p.

The differential addition of C-R eq. (4) needs, at level 4 / genus 4, the solution of
a 256-dimensional linear system (the unknown is the 256-vector theta(x+y)).  Doing
that 80 times with pure-Python elimination is ~1.3e9 field operations; here the
elimination is vectorised with numpy int64 (products < p^2, so p up to ~3e9 is safe
for int64 with the outer-product formulation below; in practice p < 10^5).

Interface: the step is the same as odd_step4.cr_isogeny_g4 but the scalar type is
F_p (ints mod p) and the kernel points are built from either
  * `lifts` (the 10 generators) + chained differential additions (level 4), or
  * `full_kernel` (all ell^g points), which is what the level-12 route provides.
"""

import itertools

import numpy as np


def solve_fp(A, b, n, p, check=True):
    """Solve an overdetermined system A x = b over F_p (m x n, n x 1).

    Gauss-Jordan with full pivoting on the augmented matrix; returns x or None.
    """
    m = A.shape[0]
    aug = np.empty((m, n + 1), dtype=np.int64)
    aug[:, :n] = A % p
    aug[:, n] = b % p
    row = 0
    piv = []
    for c in range(n):
        col = aug[row:, c]
        nz = np.nonzero(col)[0]
        if nz.size == 0:
            continue
        pr = row + int(nz[0])
        if pr != row:
            aug[[row, pr]] = aug[[pr, row]]
        inv = pow(int(aug[row, c]), -1, p)
        aug[row] = (aug[row] * inv) % p
        fac = aug[:, c].copy()
        fac[row] = 0
        aug = (aug - np.outer(fac, aug[row])) % p
        piv.append(c)
        row += 1
        if row == m:
            break
    if len(piv) < n:
        return None
    sol = np.zeros(n, dtype=np.int64)
    for i, c in enumerate(piv):
        sol[c] = aug[i, n]
    if check:
        r = (A @ sol - b) % p
        if r.any():
            raise ArithmeticError("solve_fp: residual nonzero")
    return sol


def diff_add_fp(vx, vy, vxmy, null, p, n=4, g=4, nchar=16, njs=2, check=True):
    """theta(x+y) over F_p from exact lifts (rows indexed by (i,j,chi), i over reps).

    Vectorised: the rows are built with fancy-index scatters, the character sums with
    one (16x16) sign-matrix product per (i,j).
    """
    from thetacore import Idx
    I = Idx(n, g)
    masks = list(range(2 ** g))
    step = n // 2
    tvals = np.array([I.from_digits([step * d for d in Idx(2, g).digits(u)]) for u in masks],
                     dtype=np.int64)
    S = np.array([[(-1) ** (bin(chi & tm).count("1") & 1) for tm in masks]
                  for chi in range(nchar)], dtype=np.int64)          # (nchar, 16)
    vx = np.asarray(vx, dtype=np.int64) % p
    vy = np.asarray(vy, dtype=np.int64) % p
    vxmy = np.asarray(vxmy, dtype=np.int64) % p
    null = np.asarray(null, dtype=np.int64) % p

    def gather(v, ids):
        return v[np.asarray(ids, dtype=np.int64)]

    rows, rhs = [], []
    reps = [I.from_digits([(k >> d) & 1 for d in range(g)]) for k in range(2 ** g)]
    for i in reps:
        for j in range(njs):
            pos = np.array([I.add(i, t) for t in tvals], dtype=np.int64)
            vmy = gather(vxmy, [I.add(j, t) for t in tvals])            # (16,)
            m = 0
            k = I.sub(I.sub(I.sub(I.add(m, m), i), j), 0)
            l = I.sub(I.sub(I.add(m, m), I.add(I.add(i, j), k)), 0)
            ip, jp, kp, lp = I.sub(m, i), I.sub(m, j), I.sub(m, k), I.sub(m, l)
            Dv = S @ gather(null, [I.add(k, t) for t in tvals]) * gather(null, [I.add(l, t) for t in tvals]) % p
            a = S @ (gather(vy, [I.add(I.neg(ip), t) for t in tvals])
                     * gather(vy, [I.add(jp, t) for t in tvals]) % p)
            b = S @ (gather(vx, [I.add(kp, t) for t in tvals])
                     * gather(vx, [I.add(lp, t) for t in tvals]) % p)
            for chi in range(nchar):
                if Dv[chi] % p == 0:
                    continue
                row = np.zeros(I.size, dtype=np.int64)
                np.add.at(row, pos, (S[chi] * vmy) % p)
                rows.append(row % p)
                rhs.append((a[chi] * b[chi] % p) * pow(int(Dv[chi]), -1, p) % p)
    A = np.array(rows, dtype=np.int64)
    bb = np.array(rhs, dtype=np.int64)
    sol = solve_fp(A, bb, I.size, p, check=check)
    if sol is None:
        raise ArithmeticError("diff_add_fp: rank deficient")
    return sol


def cr_isogeny_g4_fp(null, lifts, p, Fmat=None, ell=3, n=4, g=4, full_kernel=None,
                     verbose=False, max_adds=None):
    """C-R Alg. 4.3 for g=4, ell=3 over F_p."""
    from odd_step4 import default_F, kernel_of_F
    from thetacore import Idx
    Fmat = default_F(ell) if Fmat is None else Fmat
    I = Idx(n, g)
    null = np.array([int(x) % p for x in null], dtype=np.int64)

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
    nu = len(units)
    zero = tuple([0] * g)
    L = {zero: null}
    E = {zero: tuple([0] * nu)}
    if full_kernel is not None:
        for c, v in full_kernel.items():
            L[c] = np.array([int(x) % p for x in v], dtype=np.int64)
            E[c] = tuple([0] * nu)
    else:
        for c, e in units.items():
            L[c] = np.array([int(x) % p for x in lifts[c]], dtype=np.int64)
            v = [0] * nu
            v[e] = 1
            E[c] = tuple(v)

    def add3(p_, q_):
        return tuple((p_[i] + q_[i]) % ell for i in range(g))

    def sub3(p_, q_):
        return tuple((p_[i] - q_[i]) % ell for i in range(g))

    nadd = 0
    while len(L) < ell ** g:
        progressed = False
        for pp in list(L.keys()):
            for qq in list(L.keys()):
                s = add3(pp, qq)
                if s in L:
                    continue
                m = sub3(pp, qq)
                if m not in L:
                    continue
                L[s] = diff_add_fp(L[pp], L[qq], L[m], null, p, n=n, g=g)
                E[s] = tuple(2 * E[pp][k] + 2 * E[qq][k] - E[m][k] for k in range(nu))
                nadd += 1
                progressed = True
                break
            if progressed:
                break
        if not progressed:
            raise ArithmeticError("stuck with %d points" % len(L))
        if max_adds and nadd >= max_adds:
            break
    if verbose:
        print("   kernel group: %d points, %d differential additions" % (len(L), nadd))

    # alpha_p
    perm = [I.neg(b) for b in range(I.size)]
    alpha = {}
    for c in units:
        if full_kernel is not None:
            alpha[c] = 1
            continue
        v2 = L[add3(c, c)]
        v1 = L[c]
        rat = None
        for b in range(I.size):
            if v2[b] % p == 0:
                continue
            r = int(v1[perm[b]]) * pow(int(v2[b]), -1, p) % p
            if rat is None:
                rat = r
            elif rat != r:
                raise ArithmeticError("inconsistent lambda at %r" % (c,))
        alpha[c] = rat

    # change of level
    ellinv = pow(ell % n, -1, n)
    jcoef = [(Fmat[l][0] * ellinv) % n for l in range(4)]
    perms = []
    for jc in jcoef:
        gg = np.zeros(I.size, dtype=np.int64)
        for k in range(I.size):
            kd = I.digits(k)
            gg[k] = I.from_digits([(jc * d) % n for d in kd])
        perms.append(gg)
    ker = kernel_of_F(Fmat, ell, g)
    keys = list(units.keys())
    acc = np.zeros(I.size, dtype=np.int64)
    bad = 0
    for t in ker:
        Es = [0] * nu
        vec = np.ones(I.size, dtype=np.int64)
        for l in range(4):
            c = t[l]
            vec = (vec * L[c][perms[l]]) % p
            e = E[c]
            for k in range(nu):
                Es[k] += e[k]
        if any(x % ell for x in Es):
            bad += 1
            continue
        corr = 1
        for k in range(nu):
            w = Es[k] // ell
            if w:
                corr = corr * pow(int(alpha[keys[k]]), w, p) % p
        acc = (acc + corr * vec) % p
    return dict(null=acc, alpha=alpha, bad_expo=bad, nker=len(ker), nadd=nadd)
