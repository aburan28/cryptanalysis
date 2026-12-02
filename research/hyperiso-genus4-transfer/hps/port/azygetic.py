"""Port of magma_src/azygetic.m (Hanselman-Pieper-Schiavone).

All matrices are over GF(2) as lists of rows of ints; vectors are row vectors
(Magma convention: matrices act on the right, v*M).

Magma's `Solution(A, B)` solves X*A = B (row convention); we use `solve_rows`.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gf2


def J(n=4):
    Z = gf2.zeros(n, n)
    I = gf2.identity(n)
    return gf2.block_matrix([[Z, I], [I, Z]])


def J1(n=4):
    Z = gf2.zeros(n, n)
    I = gf2.identity(n)
    return gf2.block_matrix([[Z, I], [Z, Z]])


def vec_add(a, b):
    return [(x ^ y) for x, y in zip(a, b)]


def vec_dot_J(a, b, Jm):
    """a * J * b^T over GF(2)."""
    t = [sum(a[i] * Jm[i][j] for i in range(len(a))) % 2 for j in range(len(b))]
    return sum(t[j] * b[j] for j in range(len(b))) % 2


def is_azygetic(chars, Jm=None):
    """chars: list of N vectors (each length 8)."""
    if Jm is None:
        Jm = J(4)
    n = len(chars)
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                sub = [chars[i], chars[j], chars[k]]
                mat = [[vec_dot_J(sub[r], sub[s], Jm) for s in range(3)] for r in range(3)]
                if (mat[0][1] + mat[0][2] + mat[1][2]) % 2 == 0:
                    return False
    return True


def add1at2(vec):
    """Magma Add1at2."""
    if vec[1] == 1:
        return gf2.identity(8)
    a, b = vec[6], vec[7]
    if a == 1:
        s1, s2 = 1, 0
    elif b == 1:
        s1, s2 = 0, 1
    else:
        raise ValueError("Add1at2: vec has zero tail")
    I = gf2.identity(4)
    Z = gf2.zeros(4, 4)
    Bx = [[0, 0, 0, 0], [0, 0, s1, s2], [0, s1, 0, 0], [0, s2, 0, 0]]
    return gf2.block_matrix([[I, Z], [Bx, I]])


def map_orthogonal(vec):
    """Magma map_orthogonal."""
    v1 = [vec[2], vec[3]]
    v2 = [vec[6], vec[7]]
    id2 = gf2.identity(2)
    zer2 = gf2.zeros(2, 2)
    if v1 == [0, 0] and v2 == [0, 0]:
        B = [[1, 0], [0, 0]]
        ret = gf2.block_matrix([[id2, zer2], [B, id2]])
    else:
        if v2 == [0, 0]:
            S1 = gf2.identity(4)
        elif v1 == [0, 0]:
            S1 = gf2.block_matrix([[zer2, id2], [id2, zer2]])
            v1 = v2
        else:
            B = [[0, 1], [1, 0]]
            S1 = gf2.block_matrix([[id2, B], [zer2, id2]])
        i0 = 0 if v1[0] != 0 else 1
        e = [1, 0] if (2 - i0) == 1 else [0, 1]   # V2.(3-i) with i 1-based
        A = [v1[:], e]
        Ainv = gf2.inv(A)
        S2 = gf2.block_matrix([[Ainv, zer2], [zer2, gf2.transpose(A)]])
        ret = gf2.matmul(S1, S2)
    # extract 2x2 blocks of ret
    retA = [row[0:2] for row in ret[0:2]]
    retB = [row[2:4] for row in ret[0:2]]
    retC = [row[0:2] for row in ret[2:4]]
    retD = [row[2:4] for row in ret[2:4]]
    return gf2.block_matrix([[id2, zer2, zer2, zer2],
                             [zer2, retA, zer2, retB],
                             [zer2, zer2, id2, zer2],
                             [zer2, retC, zer2, retD]])


def solve_rows(A, b):
    """Solve X*A = b over GF(2): X is a row vector; A is m x n, b is length n.

    Returns X (length m) or None.  (Magma's Solution convention.)
    """
    m = len(A)
    n = len(A[0])
    # X*A = b  <=>  A^T X^T = b^T
    AT = gf2.transpose(A)
    return gf2.solve(AT, list(b))


def hyperbolic_splitting(W):
    """Return [[e1,f1],[e2,f2]] hyperbolic basis of the symplectic space with
    Gram matrix W (n x n alternating, nondegenerate)."""
    n = len(W)

    def B(u, v):
        return sum(u[i] * W[i][j] * v[j] for i in range(n) for j in range(n)) % 2

    basis = [gf2.identity(n)[i] for i in range(n)]
    pairs = []
    remaining = basis[:]
    while len(pairs) * 2 < n:
        # pick a nonzero vector
        e = None
        for v in remaining:
            if any(v):
                e = v
                break
        if e is None:
            break
        # find f with B(e,f)=1 among remaining
        f = None
        for v in remaining:
            if B(e, v) == 1:
                f = v
                break
        if f is None:
            raise ValueError("degenerate form in hyperbolic_splitting")
        pairs.append([e, f])
        # restrict to the orthogonal complement of span(e,f)
        newrem = []
        for v in remaining:
            w = v[:]
            if B(w, f) == 1:
                w = vec_add(w, e)
            if B(w, e) == 1:
                w = vec_add(w, f)
            if any(w):
                newrem.append(w)
        remaining = newrem
        # keep only a basis of the complement
        remaining = [v for v in remaining if any(v)]
        remaining = _independent(remaining, n)
    return pairs


def _independent(vecs, n):
    out = []
    for v in vecs:
        if not out:
            out = [v]
        elif gf2.rank(out + [v]) > len(out):
            out.append(v)
    return out


def _fourth_row(M, Jm):
    """Solve w*(J*M^T) = (0,0,1) for w (length 8)."""
    A = [[sum(Jm[i][k] * M[j][k] for k in range(8)) % 2 for j in range(3)] for i in range(8)]
    sol = solve_rows(A, [0, 0, 1])
    if sol is None:
        raise ValueError("map_azygetic: no solution for 4th row")
    return sol


def _extend_variants(azy, Jm):
    """All extensions obtained by adding any combination of the first three rows
    to the free fourth row (8 variants); Magma's Solution picks one of them."""
    M3 = [vec_add(azy[0], azy[1]),
          vec_add(azy[0], azy[2]),
          vec_add(vec_add(azy[0], azy[1]), vec_add(azy[2], azy[3]))]
    w0 = _fourth_row(M3, Jm)
    out = []
    for mask in range(8):
        w = list(w0)
        for i in range(3):
            if (mask >> i) & 1:
                w = vec_add(w, M3[i])
        M = [m[:] for m in M3] + [w]
        A4 = [[sum(M[i][k] * Jm[k][j] for k in range(8)) % 2 for j in range(8)] for i in range(4)]
        K = [list(v) for v in gf2.kernel(A4)]
        W = [[sum(K[i][k] * Jm[k][l] * K[j][l] for k in range(8) for l in range(8)) % 2
              for j in range(4)] for i in range(4)]
        hyp = hyperbolic_splitting(W)
        hypmat = [hyp[0][0], hyp[0][1], hyp[1][0], hyp[1][1]]
        HK = gf2.matmul(hypmat, K)
        Mall = [M[i][:] for i in range(4)] + [HK[i][:] for i in range(4)]
        out.append([Mall[i] for i in [0, 2, 4, 6, 1, 3, 5, 7]])
    return out


def _extend_to_symplectic(azy, Jm):
    M = [vec_add(azy[0], azy[1]),
         vec_add(azy[0], azy[2]),
         vec_add(vec_add(azy[0], azy[1]), vec_add(azy[2], azy[3]))]
    M = M + [_fourth_row(M, Jm)]
    A4 = [[sum(M[i][k] * Jm[k][j] for k in range(8)) % 2 for j in range(8)] for i in range(4)]
    K = [list(v) for v in gf2.kernel(A4)]
    W = [[sum(K[i][k] * Jm[k][l] * K[j][l] for k in range(8) for l in range(8)) % 2
          for j in range(4)] for i in range(4)]
    hyp = hyperbolic_splitting(W)
    hypmat = [hyp[0][0], hyp[0][1], hyp[1][0], hyp[1][1]]
    HK = gf2.matmul(hypmat, K)
    Mall = [M[i][:] for i in range(4)] + [HK[i][:] for i in range(4)]
    return [Mall[i] for i in [0, 2, 4, 6, 1, 3, 5, 7]]


def _char_shift(vec, Minv):
    TM = gf2.transpose(Minv)
    A1 = [r[0:4] for r in TM[0:4]]
    B1 = [r[4:8] for r in TM[0:4]]
    C1 = [r[0:4] for r in TM[4:8]]
    D1 = [r[4:8] for r in TM[4:8]]
    d1 = [sum(B1[i][k] * A1[i][k] for k in range(4)) % 2 for i in range(4)]
    d2 = [sum(D1[i][k] * C1[i][k] for k in range(4)) % 2 for i in range(4)]
    return vec_add(vec, d1 + d2)


def map_azygetic(azy1, azy2):
    """Magma map_azygetic: symplectic S with azy1*S = azy2 (rows)."""
    Jm = J(4)
    cands1 = _extend_variants(azy1, Jm)
    cands2 = _extend_variants(azy2, Jm)
    picked = None
    for M1 in cands1:
        if not _is_symplectic(M1):
            continue
        for M2 in cands2:
            if not _is_symplectic(M2):
                continue
            S0 = gf2.matmul(gf2.inv(M1), M2)
            # Magma's literal check: all four rows of azy1*S - azy2 are equal
            rows = []
            for i in range(4):
                rows.append([(sum(azy1[i][k] * S0[k][j] for k in range(8)) - azy2[i][j]) % 2
                             for j in range(8)])
            okall = all(rows[i] == rows[0] for i in range(1, 4))
            if okall:
                picked = (M1, M2)
                break
        if picked:
            break
    if not picked:
        raise ValueError("map_azygetic: no extension pair matches (azy1*S = azy2)")
    M1, M2 = picked
    Minv1 = gf2.inv(M1)
    Minv2 = gf2.inv(M2)
    S = gf2.matmul(Minv1, M2)
    vec1 = gf2.matmul([azy1[0]], Minv1)[0]
    vec2 = gf2.matmul([azy2[0]], Minv2)[0]
    vec1 = _char_shift(vec1, Minv1)
    vec2 = _char_shift(vec2, Minv2)

    S1add = add1at2(vec1)
    S2add = add1at2(vec2)
    vec1 = gf2.matmul([vec1], S1add)[0]
    vec2 = gf2.matmul([vec2], S2add)[0]
    assert vec1[1] == 1, "Mistake in Add1at2 (1)"
    assert vec2[1] == 1, "Mistake in Add1at2 (2)"

    Ortho1 = map_orthogonal(vec1)
    Ortho2 = map_orthogonal(vec2)
    vec1 = gf2.matmul([vec1], Ortho1)[0]
    vec2 = gf2.matmul([vec2], Ortho2)[0]
    vec1 = _char_shift(vec1, gf2.inv(Ortho1))
    vec2 = _char_shift(vec2, gf2.inv(Ortho2))
    assert vec1 == vec2, "Mistake in map_orthogonal"

    prod = gf2.matmul(Minv1, S1add)
    prod = gf2.matmul(prod, Ortho1)
    prod = gf2.matmul(prod, gf2.inv(Ortho2))
    prod = gf2.matmul(prod, gf2.inv(S2add))
    prod = gf2.matmul(prod, M2)
    return gf2.transpose(prod)


def _is_symplectic(M, n=4):
    Jm = J(n)
    return gf2.matmul(gf2.matmul(gf2.transpose(M), Jm), M) == Jm


def _build_with_solution(azy, Jm):
    M = [vec_add(azy[0], azy[1]),
         vec_add(azy[0], azy[2]),
         vec_add(vec_add(azy[0], azy[1]), vec_add(azy[2], azy[3]))]
    A = [[sum(M[i][k] * Jm[k][j] for k in range(8)) % 2 for j in range(8)] for i in range(3)]
    sol = solve_rows([list(r) for r in A], [0, 0, 1])
    if sol is None:
        raise ValueError("map_azygetic: no solution for 4th row (2)")
    M = M + [sol]
    A4 = [[sum(M[i][k] * Jm[k][j] for k in range(8)) % 2 for j in range(8)] for i in range(4)]
    K = [list(v) for v in gf2.kernel(A4)]
    W = [[sum(K[i][k] * Jm[k][l] * K[j][l] for k in range(8) for l in range(8)) % 2
          for j in range(4)] for i in range(4)]
    hyp = hyperbolic_splitting(W)
    hypmat = [hyp[0][0], hyp[0][1], hyp[1][0], hyp[1][1]]
    HK = gf2.matmul(hypmat, K)
    Mall = [M[i][:] for i in range(4)] + [HK[i][:] for i in range(4)]
    return [Mall[i] for i in [0, 2, 4, 6, 1, 3, 5, 7]]


def special_fundamental_system(azy):
    """Port of magma azygetic.m:special_fundamental_system.

    Given an azygetic system azy of 4 odd characteristics (8-vectors), returns
    (S1, S2, S) where S1, S2 are the two sets of 6 even characteristics such
    that {azy} u S1 and {azy} u S2 are azygetic, and S is the symplectic
    transformation into the standard system.
    """
    id4 = gf2.identity(4)
    zer1 = gf2.zeros(4, 1)
    zer2 = gf2.zeros(4, 2)
    triang = [[1 if j >= i else 0 for j in range(4)] for i in range(4)]
    M = [id4[i][:] for i in range(4)] + [triang[i][:] for i in range(4)]      # 8x4
    N = []
    for i in range(4):
        N.append([id4[i][j] for j in range(4)] + [0, 0])
    for i in range(4):
        N.append([0, 0, 0, 0] + [triang[i][j] for j in range(4)][0:2])
    # rebuild N properly: N = [ id 0 ; 0 | triang ] with columns 0..5
    N = []
    for i in range(4):
        N.append([id4[i][0], id4[i][1], id4[i][2], id4[i][3], 0, 0])
    for i in range(4):
        N.append([0, 0, 0, 0, triang[i][0], triang[i][1]])
    # oops: N's right block is 4x2 -> that is wrong; N is 8x6 with rows 1-4 = id|0
    # and rows 5-8 = 0 | triang.  Rebuild from the Magma expression:
    #   HorizontalJoin(id, zer2)            -> 4x6
    #   HorizontalJoin(zer1, HorizontalJoin(triang, zer1)) -> 4x6
    N = [ [id4[i][0], id4[i][1], id4[i][2], id4[i][3], 0, 0] for i in range(4) ] + \
        [ [0, triang[i][0], triang[i][1], triang[i][2], triang[i][3], 0] for i in range(4) ]
    G = [[0 if i == j else 1 for j in range(6)] for i in range(6)]
    N2 = gf2.matmul(N, G)
    Mzy = [[M[j][i] for j in range(8)] for i in range(4)]   # Transpose(M)[1..4]
    S = map_azygetic(Mzy, azy)
    A = [r[0:4] for r in S[0:4]]
    B = [r[4:8] for r in S[0:4]]
    C = [r[0:4] for r in S[4:8]]
    D = [r[4:8] for r in S[4:8]]
    d1 = [sum(B[i][k] * A[i][k] for k in range(4)) % 2 for i in range(4)]
    d2 = [sum(D[i][k] * C[i][k] for k in range(4)) % 2 for i in range(4)]
    vec = d1 + d2
    SN = gf2.matmul(S, N)
    SN2 = gf2.matmul(S, N2)
    S1 = [vec_add([SN[j][k] for j in range(8)], vec) for k in range(6)]
    S2 = [vec_add([SN2[j][k] for j in range(8)], vec) for k in range(6)]
    return S1, S2, S
