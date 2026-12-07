# Correct test for the SECOND kernel K1 = <b_i/2> (codomain Xi = -Omega^{-1}/2):
# is (H a)_chi^2 = c * D_chi * (H b'^2)_chi  with a tau-stable diagonal twist D (phases in mu_4)?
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
for seed in (51, 52, 53, 54, 55):
    r = np.random.default_rng(seed)
    A = r.uniform(-0.5,0.5,(4,4)); X = (A+A.T)/2
    tau = X + 1j*np.diag(r.uniform(1.4,2.6,4))
    Xi = -np.linalg.inv(tau)/2
    a = lvl2_null(tau); bp = lvl2_null(Xi)
    R = ((Hm@a)**2) / (Hm@(bp*bp))     # candidate: (Ha)^2 / H(b'^2)
    m = np.abs(Hm@(bp*bp)) > 1e-9*np.max(np.abs(Hm@(bp*bp)))
    mods = np.abs(R)[m]
    ph = np.round(np.angle(R/R[0])/(np.pi/2)).astype(int) % 4
    print("seed %d: |R| max/min = %.4f ; phase pattern: %s" % (seed, mods.max()/mods.min(), ph))
    pats.append(ph)
print("STABLE:", all((p==pats[0]).all() for p in pats), "pattern:", pats[0])
