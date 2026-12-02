"""Siegel reduction of a genus-4 period matrix (a la Magma's SiegelReduction).

Returns (tau_red, Pi_red) where tau_red = A tau A^T with A unimodular after
translation and LLL reduction of Im(tau), and Pi_red is the correspondingly
transformed big period matrix (so that tau_red = Pi1_red^{-1} Pi2_red).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath
import numeric as nm


def cholesky(Y):
    """Factor Y = B^T B via an eigendecomposition (robust for nearly singular
    Y).  Returns B (numpy) whose rows form a basis with Gram matrix Y."""
    import numpy as np
    n = len(Y)
    A = np.array([[float(mpmath.re(Y[i][j])) for j in range(n)] for i in range(n)])
    A = (A + A.T) / 2
    w, V = np.linalg.eigh(A)
    w = np.maximum(w, 1e-12 * max(1.0, float(np.max(np.abs(w)))))
    return (np.sqrt(w)[:, None] * V.T)


def lll(B, delta=0.75):
    """LLL-reduce the rows of a real numpy matrix B (n x n).

    Returns a unimodular integer matrix U (numpy int) with U*B reduced."""
    import numpy as np
    B = np.array(B, dtype=float)
    U = np.eye(B.shape[0], dtype=np.int64)

    def gram(i, j):
        return float(B[i] @ B[j])

    k = 1
    n = B.shape[0]
    while k < n:
        for j in range(k - 1, -1, -1):
            mu = gram(k, j) / gram(j, j)
            q = int(np.rint(mu))
            if q != 0:
                B[k] = B[k] - q * B[j]
                U[k] = U[k] - q * U[j]
        if gram(k, k) >= (delta - 0.25) * gram(k - 1, k - 1):
            k += 1
        else:
            B[[k, k - 1]] = B[[k - 1, k]]
            U[[k, k - 1]] = U[[k - 1, k]]
            k = max(k - 1, 1)
    return U


def siegel_reduce(tau, Pi1, Pi2, maxiter=50, verbose=False):
    """Iterate translation (Re part) and LLL reduction of Im(tau)."""
    tau = [[mpmath.mpc(tau[i][j]) for j in range(4)] for i in range(4)]
    Pi1 = [[mpmath.mpc(Pi1[i][j]) for j in range(4)] for i in range(4)]
    Pi2 = [[mpmath.mpc(Pi2[i][j]) for j in range(4)] for i in range(4)]
    for it in range(maxiter):
        # translate the real part into [-1/2, 1/2]
        B = [[int(mpmath.nint(mpmath.re(tau[i][j]))) for j in range(4)] for i in range(4)]
        changed = any(B[i][j] for i in range(4) for j in range(4))
        if changed:
            tau = [[tau[i][j] - B[i][j] for j in range(4)] for i in range(4)]
            Pi2 = [[Pi2[i][j] - sum(Pi1[i][k] * B[k][j] for k in range(4)) for j in range(4)]
                   for i in range(4)]
        # LLL on Im(tau)
        Y = [[mpmath.im(tau[i][j]) for j in range(4)] for i in range(4)]
        Bmat = cholesky(Y)          # B^T B = Y
        U = lll(Bmat.T)             # reduce the columns of B: U^T Y U reduced
        U = [[int(U[i][j]) for j in range(4)] for i in range(4)]
        trivial = all(U[i][j] == (1 if i == j else 0) for i in range(4) for j in range(4))
        if trivial:
            if not changed:
                break
            continue
        # LLL reduced U Y U^T, so apply tau' = A tau A^T with A = U
        At = [[U[i][j] for j in range(4)] for i in range(4)]      # A = U
        tau = [[sum(At[i][a] * tau[a][b] * At[j][b] for a in range(4) for b in range(4))
                for j in range(4)] for i in range(4)]
        Ainv = nm.inv([[mpmath.mpc(At[i][j]) for j in range(4)] for i in range(4)])
        Pi1 = nm.mul(nm.mat(Pi1), Ainv)
        Pi2 = nm.mul(nm.mat(Pi2), [[mpmath.mpc(At[j][i]) for j in range(4)] for i in range(4)])
        if verbose:
            print("  iteration %d: reduced" % it)
    return tau, Pi1, Pi2


if __name__ == "__main__":
    import driver as rr
    mpmath.mp.dps = 60
    Pi = rr.load_Pi()
    Pi1 = [r[:4] for r in Pi]
    Pi2 = [r[4:] for r in Pi]
    PiJ = [Pi2[i] + Pi1[i] for i in range(4)]
    A = [r[:4] for r in PiJ]
    B = [r[4:] for r in PiJ]
    tau = nm.mul(nm.inv(A), B)
    print("before: Im eigen =", [mpmath.nstr(x, 5) for x in
                                 mpmath.eigsy(mpmath.matrix([[x.imag for x in r] for r in tau]))[0]])
    tau_r, P1, P2 = siegel_reduce(tau, A, B, verbose=True)
    print("after:  Im eigen =", [mpmath.nstr(x, 5) for x in
                                 mpmath.eigsy(mpmath.matrix([[x.imag for x in r] for r in tau_r]))[0]])
    print("max |Re| =", mpmath.nstr(max(abs(x.real) for r in tau_r for x in r), 5))
