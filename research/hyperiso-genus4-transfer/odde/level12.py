"""level12.py -- level-12 theta null points, the translation action, and the kernel map.

Conventions (C-R): theta^{(n)}_c(z) = Theta[0; c/n](z, tau/n), c in (Z/n)^g,
n^g values.  For g = 4, n = 12 that is 20736 values.

Two facts, both validated numerically over C (see scratch/ or the log):

(1) theta series with the m = r + n*j split: convergence exp(-pi n lam |j|^2) and a
    factorised (per-coordinate) length-n DFT over (Z/n)^g:

      theta^{(n)}_c(z) = sum_{r in (Z/n)^g} A_z[r] * omega^{r.c},   omega = e^{2 pi i/n},
      A_z[r] = sum_{j in Z^g} exp(pi i (r+n j)^T tau (r+n j)/n + 2 pi i (r+n j)^T z).

(2) TRANSLATION ACTION.  For t = (alpha + tau beta)/n with alpha, beta in Z^g:

      theta^{(n)}_c(z + t) = exp(-(pi i/n) beta^T tau beta - 2 pi i beta^T(z + c/n)
                                  - 2 pi i (beta.alpha)/n) * theta^{(n)}_{c+alpha}(z).

    So in the tau direction the action is DIAGONAL (monomial) and in the alpha
    direction it is an index shift: the whole action is monomial.  This is the
    level-12 "translation action" used to produce the 3-torsion theta coordinates
    from a level-12 null point:

      t = (a + tau b)/3  ->  alpha = 4a, beta = 4b (mod 12), and at z = 0

      theta^{(12)}_c(t) = zeta_3^{-(b.c)} * exp(global scalar(t)) * Q12[c + 4a],

    with zeta_3 = omega^4 a cube root of unity.  The global scalar depends on tau
    and is irrelevant (the step uses the kernel vectors projectively).
"""

import numpy as np


def omega(n):
    return np.exp(2j * np.pi / n)


def digits(idx, n, g):
    d = []
    for _ in range(g):
        d.append(idx % n)
        idx //= n
    return d


def code(ds, n):
    c = 0
    for i, d in enumerate(ds):
        c += (d % n) * (n ** i)
    return c


def theta12(tau, z=None, n=12, N=2):
    """Level-n theta values for g = 4 (n^4 values), by the r + n*j split + factorised DFT."""
    g = 4
    tau = np.array(tau, dtype=complex)
    z = np.zeros(g, dtype=complex) if z is None else np.array(z, dtype=complex)
    # A_z[r] for all r in (Z/n)^g
    js = np.array([digits(i, n, g) for i in range(n ** g)], dtype=float)  # r-vectors
    ns = np.array(np.meshgrid(*[np.arange(-N, N + 1)] * g, indexing="ij")).reshape(g, -1).T
    A = np.zeros(n ** g, dtype=complex)
    w = omega(n)
    for idx, r in enumerate(js.astype(int)):
        M = r[None, :] + n * ns
        q = np.einsum("ni,ij,nj->n", M, tau / n, M)
        lin = M @ z
        A[idx] = np.sum(np.exp(1j * np.pi * q + 2j * np.pi * lin))
    # factorised DFT over the 4 coordinates: B[b] = sum_r A[r] w^{r.b}
    B = A.reshape((n,) * g)
    for axis in range(g):
        B = np.fft.ifft(B, axis=axis) * n
    return B.reshape(-1)


def translate12(Q12, a, b, n=12, g=4):
    """Level-n theta coordinates of the point t = (a + tau b)/n, up to a global scalar.

    a, b in (Z/n)^g (the canonical lift (a + tau b)/n); uses the monomial action.
    Returns a dict c -> value.
    """
    w = omega(n)
    zeta = np.exp(2j * np.pi / n) ** (n // 3)          # cube root of unity = w^{n/3}
    out = np.zeros(n ** g, dtype=complex)
    for cidx in range(n ** g):
        cd = digits(cidx, n, g)
        shift = [(cd[i] + 4 * a[i]) % n for i in range(g)]
        phase = zeta ** (-sum(b[i] * cd[i] for i in range(g)))
        out[cidx] = phase * Q12[code(shift, n)]
    return out
