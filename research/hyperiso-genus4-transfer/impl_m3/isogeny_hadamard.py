# Numerical test of the level-2 (2,...,2)-isogeny relation (Dartois arXiv:2407.15492 Eq. (20)):
#   (H b)_chi^2 = (H a^2)_chi   up to a common scalar,
# between a = level-2 null point at Omega (domain) and b = level-2 null point at Omega/2
# (the codomain of the standard-kernel (2,2,2,2)-isogeny, which analytically IS period halving).
import numpy as np, itertools
def lvl2_null(tau, N=10):
    """the 16 constants theta[eps/2; 0](0|tau), indexed by eps in (Z/2)^4 (bit i = coordinate i)."""
    out = np.zeros(16, dtype=complex)
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Qg = np.einsum('ni,ij,nj->n', grid, tau, grid)
    for eps in range(16):
        a = np.array([(eps>>i)&1 for i in range(4)], float)/2
        w = tau @ a; c0 = a @ (tau @ a)
        q = Qg + 2.0*(grid @ w) + c0
        out[eps] = np.sum(np.exp(1j*np.pi*q))   # b=0 so the 2-pi-i phase is exp(2 pi i (n+a).0 = 1? NO:
        # phase exp(2 pi i (n+a)^t (z + b)) with z=0,b=0 -> 1  -- but careful: a@b = 0 too. OK.
    return out
# NOTE: theta[a;b](0) = sum exp(pi i (n+a) tau (n+a) + 2 pi i (n+a)^t b). With b = 0 the phase is 1. OK.
def H(v, mode):
    # Hadamard-type transforms of a 16-vector, trying index conventions
    out = np.zeros(16, dtype=complex)
    for chi in range(16):
        s = 0j
        for eps in range(16):
            d = bin(chi & eps).count('1') if mode == 0 else bin(((chi>>0)&1)*((eps>>0)&1) ).count('1')
            # mode 0: dot in (Z/2)^4 with bit i = coord i. We also try transposed/reflected below via permutations.
            s += ((-1)**bin(chi & eps).count('1')) * v[eps]
        out[chi] = s
    return out
def rel(x, y):
    # is y = c x componentwise up to one scalar? return max relative deviation from best c
    m = np.abs(x) > 1e-9 * np.max(np.abs(x))
    c = (y[m] @ x.conjugate()[m]) / (x[m] @ x.conjugate()[m])
    return np.max(np.abs(y[m] - c*x[m]) / np.max(np.abs(y[m]))), c
for seed in (31, 32, 33):
    r = np.random.default_rng(seed)
    A = r.uniform(-0.5,0.5,(4,4)); X = (A+A.T)/2
    tau = X + 1j*np.diag(r.uniform(1.4,2.6,4))
    a = lvl2_null(tau)          # domain
    b = lvl2_null(tau/2)        # codomain of the standard (2,...,2)-isogeny
    asq, bsq = a*a, b*b
    # candidate relations (all up to one scalar):
    tests = {
      "(H b^2) ~ a^2":  rel(H(bsq,0), asq),
      "(H a^2) ~ b^2":  rel(H(asq,0), bsq),
      "b^2 ~ (H a^2)":  rel(bsq, H(asq,0)),
      "a^2 ~ (H b^2)":  rel(asq, H(bsq,0)),
      "b ~ H a":        rel(b, H(a,0)),
      "a ~ H b":        rel(a, H(b,0)),
      "b^2 ~ a^2":      rel(bsq, asq),
    }
    print("seed %d:" % seed)
    for k, (dev, c) in tests.items():
        print("   %-16s max rel dev = %.2e   (scalar c = %.4f%+.4fi)" % (k, dev, (c.real if hasattr(c,'real') else c), c.imag if hasattr(c,'imag') else 0))
