"""Minimal GF(2) linear algebra (pure python ints) used by the HPS port."""
import itertools


def matmul(A, B):
    m = len(A)
    n = len(B)
    p = len(B[0]) if B else 0
    out = [[0] * p for _ in range(m)]
    for i in range(m):
        Ai = A[i]
        for k in range(n):
            if Ai[k]:
                Bk = B[k]
                for j in range(p):
                    out[i][j] ^= Bk[j]
    return out


def matadd(A, B):
    return [[a ^ b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def transpose(A):
    return [list(c) for c in zip(*A)]


def identity(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def zeros(m, n):
    return [[0] * n for _ in range(m)]


def rref(A):
    """Return (R, pivots) reduced row echelon form over GF(2)."""
    A = [row[:] for row in A]
    m = len(A)
    n = len(A[0]) if m else 0
    piv = []
    r = 0
    for c in range(n):
        p = None
        for i in range(r, m):
            if A[i][c]:
                p = i
                break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        for i in range(m):
            if i != r and A[i][c]:
                A[i] = [a ^ b for a, b in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == m:
            break
    return A, piv


def rank(A):
    _, piv = rref(A)
    return len(piv)


def inv(A):
    n = len(A)
    Aug = [A[i][:] + identity(n)[i] for i in range(n)]
    R, piv = rref(Aug)
    assert piv[:n] == list(range(n)), "matrix not invertible"
    return [row[n:] for row in R]


def solve(A, b):
    """Solve A x = b over GF(2); returns one solution (list) or None."""
    m = len(A)
    n = len(A[0])
    R = [A[i][:] + [b[i]] for i in range(m)]
    piv = []
    r = 0
    for c in range(n):
        p = None
        for i in range(r, m):
            if R[i][c]:
                p = i
                break
        if p is None:
            continue
        R[r], R[p] = R[p], R[r]
        for i in range(m):
            if i != r and R[i][c]:
                R[i] = [x ^ y for x, y in zip(R[i], R[r])]
        piv.append(c)
        r += 1
        if r == m:
            break
    for i in range(m):
        if all(x == 0 for x in R[i][:n]) and R[i][n]:
            return None
    x = [0] * n
    for i, c in enumerate(piv):
        x[c] = R[i][n]
    return x


def kernel(A):
    """Basis of the right kernel of A (vectors v with A v = 0), as list of lists."""
    m = len(A)
    n = len(A[0])
    R, piv = rref(A)
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = [0] * n
        v[f] = 1
        for i, c in enumerate(piv):
            v[c] = R[i][f]
        basis.append(v)
    return basis


def nullspace_rows(A):
    """Basis of the left kernel: rows v with v A = 0."""
    return kernel(transpose(A))


def span_contains(basis, v):
    """Whether v lies in the span of basis (over GF(2))."""
    if not basis:
        return all(x == 0 for x in v)
    A = [b[:] for b in basis] + [list(v)]
    return rank(A) == rank(basis)


def echelon_with_transform(A):
    """Return (E, T) with T*A = E, E the reduced Echelon form, T invertible."""
    m = len(A)
    n = len(A[0]) if m else 0
    E = [row[:] for row in A]
    T = identity(m)
    r = 0
    for c in range(n):
        p = None
        for i in range(r, m):
            if E[i][c]:
                p = i
                break
        if p is None:
            continue
        E[r], E[p] = E[p], E[r]
        T[r], T[p] = T[p], T[r]
        for i in range(m):
            if i != r and E[i][c]:
                E[i] = [a ^ b for a, b in zip(E[i], E[r])]
                T[i] = [a ^ b for a, b in zip(T[i], T[r])]
        r += 1
        if r == m:
            break
    return E, T


def block_matrix(blocks):
    """blocks: list of rows of matrices (all same shape per row)."""
    out = []
    for row in blocks:
        h = len(row[0])
        m = len(row[0])
        nrows = len(row[0])
        for i in range(nrows):
            r = []
            for b in row:
                r.extend(b[i])
            out.append(r)
    return out


def diagonal_join(A, B):
    return block_matrix([[A, zeros(len(A), len(B[0]))], [zeros(len(B), len(A[0])), B]])
