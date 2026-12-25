# Independent spot-check of impl_m4's T3 claim: for K1 = <b_i/2>, Xi = -Omega^{-1}/2,
#   (H b'^2)_chi = det(-Omega) * (H c)_chi^2 ,  b'_eps = theta[eps/2;0](0|Xi),  c_delta = theta[0;delta/2](0|Omega)
import numpy as np, itertools as it
def th(a, b, tau, N=12):
    a = np.asarray(a, float); b = np.asarray(b, float)
    grid = np.array(list(it.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    w = tau @ a; c0 = a @ (tau @ a)
    q = Q + 2.0*(grid @ w) + c0
    return np.sum(np.exp(2j*np.pi*(grid @ b + a @ b)) * np.exp(1j*np.pi*q))
half = lambda m: np.array([(m>>i)&1 for i in range(4)], float)/2
zero = np.zeros(4)
Hm = np.array([[(-1)**bin(chi & eps).count('1') for eps in range(16)] for chi in range(16)], dtype=complex)
for seed in (61, 62, 63):
    r = np.random.default_rng(seed)
    A = r.uniform(-0.5,0.5,(4,4)); X = (A+A.T)/2
    tau = X + 1j*np.diag(r.uniform(1.4,2.6,4))
    Xi = -np.linalg.inv(tau)/2
    bp = np.array([th(half(e), zero, Xi) for e in range(16)])       # codomain null point
    c  = np.array([th(zero, half(d), tau) for d in range(16)])      # second-kind domain constants
    lhs = Hm @ (bp*bp)
    rhs = np.linalg.det(-tau) * (Hm @ c)**2
    dev = np.max(np.abs(lhs - rhs))/np.max(np.abs(rhs))
    print("seed %d: max |(H b'^2) - det(-Om)(H c)^2| / scale = %.2e  %s" % (
        seed, dev, "VALIDATED" if dev < 1e-10 else "FAILS"))
    # control: with first-kind domain constants (my 21(f) mistake)
    a1 = np.array([th(half(e), zero, tau) for e in range(16)])
    dev2 = np.max(np.abs(Hm@(bp*bp) - np.linalg.det(-tau)*(Hm@a1)**2))/np.max(np.abs(rhs))
    print("        control (first-kind domain constants): %.2e (should FAIL, i.e. be large)" % dev2)
