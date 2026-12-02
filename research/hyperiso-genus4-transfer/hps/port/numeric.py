"""Small numerical linear algebra layer (mpmath based) used by the HPS port.

Everything here works with lists of lists of mpmath mpf/mpc, at the precision
set in mpmath.mp.dps.  Matrices are plain Python lists (row major).
"""
import mpmath


def D(x):
    """Coerce to mpmath number of the current precision."""
    if isinstance(x, mpmath.mpc) or isinstance(x, mpmath.mpf):
        return x
    if isinstance(x, complex):
        return mpmath.mpc(repr(x.real), repr(x.imag))
    return mpmath.mpf(str(x))


def mat(M, m=None, n=None):
    """Coerce a matrix (list of lists / flint / sage) to mpmath rows."""
    if hasattr(M, "nrows") and hasattr(M, "ncols"):
        return [[D(M[i, j]) for j in range(M.ncols())] for i in range(M.nrows())]
    rows = [[D(x) for x in row] for row in M]
    return rows


def shape(M):
    return len(M), (len(M[0]) if M else 0)


def mul(A, B):
    m, n = shape(A)
    n2, p = shape(B)
    assert n == n2, (n, n2)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(p)] for i in range(m)]


def add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def scale(A, c):
    return [[x * c for x in row] for row in A]


def transpose(A):
    return [list(col) for col in zip(*A)]


def zeros(m, n):
    return [[mpmath.mpc(0) for _ in range(n)] for _ in range(m)]


def identity(n):
    return [[mpmath.mpc(1) if i == j else mpmath.mpc(0) for j in range(n)] for i in range(n)]


def inv(A):
    n = len(A)
    IA = mpmath.inverse(mpmath.matrix(A))
    return [[mpmath.mpc(IA[i, j]) for j in range(n)] for i in range(n)]


def solve(A, b):
    """Solve A x = b (square A, b list)."""
    n = len(A)
    B = mpmath.matrix(A)
    bb = mpmath.matrix([D(x) for x in b])
    return list(mpmath.lu_solve(B, bb))


def vec_mat(v):
    return [[D(x)] for x in v]


def svd(A):
    """Return U, S, V with A = U diag(S) V^T; U is m x k, S length k=min(m,n),
    V is n x n (columns are the right singular vectors)."""
    U0, S0, V0 = mpmath.svd(mpmath.matrix(A))
    m, n = shape(A)
    k = min(m, n)
    U = [[U0[i, j] for j in range(k)] for i in range(m)]
    S = [S0[i, 0] for i in range(k)]
    V = [[V0[i, j] for j in range(n)] for i in range(n)]
    return U, S, V


def rref_hp(A, rel=mpmath.mpf("1e-20")):
    """Row reduction with partial pivoting at mpmath precision.

    Returns (R, pivots).  Rows below the rank are zero.
    """
    R = [[D(x) for x in row] for row in A]
    m, n = shape(R)
    if m == 0:
        return [], []
    scale = max(abs(x) for row in R for x in row)
    tol = scale * rel if scale > 0 else rel
    piv = []
    r = 0
    for c in range(n):
        # find pivot
        p = None
        best = tol
        for i in range(r, m):
            if abs(R[i][c]) > best:
                best = abs(R[i][c])
                p = i
        if p is None:
            continue
        R[r], R[p] = R[p], R[r]
        pv = R[r][c]
        R[r] = [x / pv for x in R[r]]
        for i in range(m):
            if i != r and R[i][c] != 0:
                f = R[i][c]
                R[i] = [a - f * b for a, b in zip(R[i], R[r])]
        piv.append(c)
        r += 1
        if r == m:
            break
    # zero out the rows below rank
    for i in range(r, m):
        R[i] = [mpmath.mpc(0)] * n
    return R[:r], piv


def kernel(A, tol=None, rel=mpmath.mpf("1e-20")):
    """Basis of the right kernel of A (list of vectors), via row reduction.

    Returns a list of vectors v (length n) with A v = 0.
    """
    m, n = shape(A)
    if m == 0:
        return [list(e) for e in identity(n)]
    R, piv = rref_hp(A, rel=rel)
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = [mpmath.mpc(0)] * n
        v[f] = mpmath.mpc(1)
        for i, c in enumerate(piv):
            v[c] = -R[i][f]
        basis.append(v)
    return basis


def rank(A, rel=mpmath.mpf("1e-20")):
    R, piv = rref_hp(A, rel=rel)
    return len(piv)


def flatten(A):
    return [x for row in A for x in row]


def norm(v):
    return mpmath.sqrt(sum(abs(x) ** 2 for x in v))
