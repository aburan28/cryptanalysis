"""fq_start.py -- NATIVE F_p construction of a genus-2 level-2 theta null point from the curve.

Genus-2 Thomae (determined and validated here; see STATUS.md):
for the deg-6 model y^2 = prod_{i=1}^6 (x - e_i) and even characteristics
e = (a,b) in (Z/2)^4 matched to partitions {S, S^c} of the six roots (|S|=3),

      Theta_e(0)^4  =  A * prod_{i<j, i,j in S} (e_i-e_j) * prod_{i<j, i,j in S^c} (e_i-e_j)

with ONE curve-dependent constant A (verified for all 10 even characteristics to
1e-14 over C).  So the level-(2,2) theta constants need only a SQUARE root over
F_p, and the level-2 null point then follows from C-R's "squaring" formula by
solving a 10x10 linear system for the products theta_b theta_c.

Everything is exact F_p / F_{p^2} arithmetic: the START of an odd-ell walk with
no complex detour.
"""

import itertools

from thetacore import Idx

# even characteristics (a,b) -> partition of the six root indices (0..5).
# Determined empirically against the theta series over C (scratch/match_check.py);
# it encodes a level structure; any consistent choice is usable.
MATCH = {
    (0, 3): ((0, 1, 2), (3, 4, 5)),
    (0, 1): ((0, 4, 5), (1, 2, 3)),
    (3, 3): ((0, 1, 3), (2, 4, 5)),
    (0, 2): ((0, 1, 5), (2, 3, 4)),
    (2, 1): ((0, 2, 3), (1, 4, 5)),
    (1, 2): ((0, 1, 4), (2, 3, 5)),
    (3, 0): ((0, 3, 4), (1, 2, 5)),
    (2, 0): ((0, 3, 5), (1, 2, 4)),
    (1, 0): ((0, 2, 5), (1, 3, 4)),
    (0, 0): ((0, 2, 4), (1, 3, 5)),
}


def even_chars():
    return [(a, b) for a in range(4) for b in range(4)
            if not (bin(a & b).count("1") & 1)]


def thomae_P(roots, part):
    """prod of differences inside each block (the Thomae numerator)."""
    S, T = part
    v = 1
    for i, j in itertools.combinations(S, 2):
        v = v * (roots[i] - roots[j])
    for i, j in itertools.combinations(T, 2):
        v = v * (roots[i] - roots[j])
    return v


def products_from_thetas(th_sq, F):
    """Solve 4*Theta[a;b]^2 = sum_beta (-1)^{a'.beta'} p_{b+beta,beta} for the 10 products."""
    I = Idx(2, 2)
    pair_index = {}
    idx = 0
    for b in range(4):
        for c in range(4):
            if b <= c:
                pair_index[(b, c)] = idx
                idx += 1
    nrow = len(even_chars())
    A = [[F.zero() for _ in range(10)] for _ in range(nrow)]
    rhs = [F.zero() for _ in range(nrow)]
    for r, (a, b) in enumerate(even_chars()):
        for beta in range(4):
            ab = sum(((a >> i) & 1) * ((beta >> i) & 1) for i in range(2)) % 2
            sgn = -1 if ab else 1
            c = I.add(b, beta)
            lo, hi = min(c, beta), max(c, beta)
            A[r][pair_index[(lo, hi)]] = F.add(A[r][pair_index[(lo, hi)]], F.from_int(sgn))
        rhs[r] = th_sq[(a, b)]
    sol = _solve(A, rhs, 10, F)
    return {k: sol[i] for k, i in pair_index.items()}


def _solve(A, b, n, F):
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        piv = None
        for r in range(c, n):
            if not F.is_zero(M[r][c]):
                piv = r
                break
        if piv is None:
            raise ArithmeticError("singular system")
        M[c], M[piv] = M[piv], M[c]
        inv = F.inv(M[c][c])
        M[c] = [F.mul(x, inv) for x in M[c]]
        for r in range(n):
            if r == c or F.is_zero(M[r][c]):
                continue
            f = M[r][c]
            M[r] = [F.sub(M[r][j], F.mul(f, M[c][j])) for j in range(n + 1)]
    return [M[i][n] for i in range(n)]


def theta_constants_from_roots(roots, F):
    """{even (a,b): Theta_(a,b)(0)^2} up to one common scale (square roots in F)."""
    out = {}
    for k in even_chars():
        P = thomae_P(roots, MATCH[k])
        P = F.from_int(P)
        s = F.sqrt(P)
        if s is None:
            raise ArithmeticError("no square root of %r" % (P,))
        out[k] = s
    return out


def null_point_from_roots(roots, F):
    """Level-2 theta null point of y^2 = prod(x - roots) over F, up to scale."""
    th = theta_constants_from_roots(roots, F)
    prod = products_from_thetas(th, F)
    t0 = F.sqrt(prod[(0, 0)])
    if t0 is None:
        raise ArithmeticError("no sqrt of p00")
    Q = [t0]
    for b in range(1, 4):
        Q.append(F.mul(prod[(0, b)], F.inv(t0)))
    for b in range(1, 4):
        if F.mul(Q[b], Q[b]) != prod[(b, b)]:
            raise ArithmeticError("inconsistent product p_%d%d" % (b, b))
    return Q
