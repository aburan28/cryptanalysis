# Corrected reading of Dartois Eq (20) at x=0:  (H b)_chi^2 = (H a^2)_chi   (entrywise square AFTER Hadamard)
# Test both directions between a = null(tau) and b = null(tau/2) (standard-kernel (2,...,2)-isogeny).
import numpy as np, itertools
def lvl2_null(tau, N=11):
    out = np.zeros(16, dtype=complex)
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Qg = np.einsum('ni,ij,nj->n', grid, tau, grid)
    for eps in range(16):
        a = np.array([(eps>>i)&1 for i in range(4)], float)/2
        w = tau @ a; c0 = a @ (tau @ a)
        q = Qg + 2.0*(grid @ w) + c0
        out[eps] = np.sum(np.exp(1j*np.pi*q))
    return out
Hm = np.array([[(-1)**bin(chi & eps).count('1') for eps in range(16)] for chi in range(16)], dtype=complex)
def rel(x, y):
    m = np.abs(x) > 1e-8*np.max(np.abs(x))
    c = (y[m] @ x.conjugate()[m])/(x[m] @ x.conjugate()[m])
    return np.max(np.abs(y[m]-c*x[m])/np.max(np.abs(y[m]))), c
for seed in (31, 32, 33):
    r = np.random.default_rng(seed)
    A = r.uniform(-0.5,0.5,(4,4)); X = (A+A.T)/2
    tau = X + 1j*np.diag(r.uniform(1.4,2.6,4))
    a = lvl2_null(tau); b = lvl2_null(tau/2)
    tests = {
      "(H b)^2 ~ H(a^2)": rel((Hm@b)**2, Hm@(a*a)),
      "(H a)^2 ~ H(b^2)": rel((Hm@a)**2, Hm@(b*b)),
      "(H b)^2 ~ a^2":    rel((Hm@b)**2, a*a),
      "b^2 ~ H(a^2)":     rel(b*b, Hm@(a*a)),
    }
    print("seed %d:" % seed)
    for k,(dev,c) in tests.items():
        print("   %-18s max rel dev = %.2e" % (k, dev))
