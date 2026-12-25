# Second kernel: K = <b_i/2> (the "S-kernel"). Quotient torus C/((1/2)Z + Omega Z) ~ C/(Z + 2 Omega Z)
# (rescale z -> 2z). Test: is b'_chi^2 = c * (-1)^{q(chi)} * (1/16)(H (H a)^2)_chi  (i.e. the standard
# relation with a diagonal sign twist = quadratic form), with the SAME sign pattern across tau?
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
    a = lvl2_null(tau)
    std = (Hm @ ((Hm @ a)**2))/16          # this is b^2 for the STANDARD kernel (validated)
    for name, Xi in [("2*Om", 2*tau), ("-2*Om", -2*tau), ("-Om^-1/... skip", None)]:
        if Xi is None: continue
        bp = lvl2_null(Xi)
        m = np.abs(std) > 1e-9
        R = (bp*bp)/std
        mods = np.abs(R)[m]
        pat = np.sign(np.round(np.real(R/np.exp(1j*np.angle(R[0])))) )  # pattern relative to R_0
        ang = np.round(np.angle(R/R[0])/ (np.pi/2)) * (np.pi/2)   # phases in units of pi/2
        print("seed %d Xi=%s: |R| ratio max/min = %.3f ; R/R0 phases (pi/2 units): %s" % (
            seed, name, mods.max()/mods.min(), np.round(np.angle(R/R[0])/(np.pi/2)).astype(int)))
        pats.append(np.round(np.angle(R/R[0])/(np.pi/2)).astype(int))
p0 = pats[0]
print("pattern stability across tau (2*Om):", all((p == p0).all() for p in pats[0::3]))
