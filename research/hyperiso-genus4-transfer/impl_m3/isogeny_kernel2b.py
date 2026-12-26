# K = <b_i/2>: symplectic basis of (Lambda' = (1/2)Z + Omega Z, E'=2E) is {a'=e_i/2, b'=-Omega e_i}
# (E'(a'_i,b'_j) = delta_ij), giving codomain period Xi = -Omega^{-1}/2.
# Test: b'_chi^2 = c * i^{q(chi)} * (1/16)(H (Ha)^2)_chi with a tau-STABLE phase pattern.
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
pats = []
for seed in (51, 52, 53, 54):
    r = np.random.default_rng(seed)
    A = r.uniform(-0.5,0.5,(4,4)); X = (A+A.T)/2
    tau = X + 1j*np.diag(r.uniform(1.4,2.6,4))
    Xi = -np.linalg.inv(tau)/2
    a = lvl2_null(tau); bp = lvl2_null(Xi)
    std = (Hm @ ((Hm @ a)**2))/16    # = b^2 for the standard kernel
    R = (bp*bp)/std
    m = np.abs(std) > 1e-9*np.max(np.abs(std))
    mods = np.abs(R)[m]
    ph = np.round(np.angle(R/R[0])/(np.pi/2)).astype(int) % 4   # in {0,1,2,3} = units of i
    print("seed %d: |R| max/min = %.4f ; phase pattern (i^k, k mod 4): %s" % (seed, mods.max()/mods.min(), ph))
    pats.append(ph)
print("STABLE across tau:", all((p == pats[0]).all() for p in pats), "-> pattern:", pats[0])
