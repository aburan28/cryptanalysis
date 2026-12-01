# Search for the LEVEL-4 isogeny relation between a4[c] = Theta[0;c/4](0|Om/4) (domain level-4 null
# point) and b4[c] = Theta[0;c/4](0|Om/8) (codomain level-4 null point, standard kernel = halving).
# Candidates: (H4 a4)_chi^2 = (H4 b4^2)_chi and variants, with H4 a level-4 DFT-type matrix.
import numpy as np, itertools
C4 = list(itertools.product(range(4), repeat=4))
idx = {c: i for i, c in enumerate(C4)}
def lvl4_null(tau, N=16):
    """Theta[0; c/4](0|tau) for c in (Z/4)^4 -- the level-4 null point of the torus with period tau."""
    tau4 = tau/4
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Qg = np.einsum('ni,ij,nj->n', grid, tau4, grid)
    e = np.exp(1j*np.pi*Qg)
    return np.array([np.sum(np.exp(2j*np.pi*(grid @ (np.array(c,float)/4))) * e) for c in C4])
def H4gen(mode):
    M = np.zeros((256,256), dtype=complex)
    for chi in C4:
        for c in C4:
            d = sum(chi[i]*c[i] for i in range(4))
            if mode == 0: M[idx[chi], idx[c]] = np.exp(-2j*np.pi*d/4)   # exp(-2 pi i chi.c/4)
            elif mode == 1: M[idx[chi], idx[c]] = np.exp(2j*np.pi*d/4)
            elif mode == 2: M[idx[chi], idx[c]] = np.exp(-1j*np.pi*d/2)
            elif mode == 3: M[idx[chi], idx[c]] = np.exp(1j*np.pi*d/2)
    return M
def rel(x, y):
    m = np.abs(x) > 1e-8*np.max(np.abs(x))
    c = (y[m] @ x.conjugate()[m])/(x[m] @ x.conjugate()[m])
    return np.max(np.abs(y[m]-c*x[m])/np.max(np.abs(y[m])))
for seed in (41, 42):
    r = np.random.default_rng(seed)
    A = r.uniform(-0.4,0.4,(4,4)); X = (A+A.T)/2
    tau = X + 1j*np.diag(r.uniform(1.6,2.8,4))   # tau/8 has Im >= 0.2
    a4 = lvl4_null(tau, N=16)
    b4 = lvl4_null(tau/2, N=22)
    print("seed %d: |a4| range %.3f..%.3f ; |b4| range %.3f..%.3f" % (seed, np.min(np.abs(a4)), np.max(np.abs(a4)), np.min(np.abs(b4)), np.max(np.abs(b4))))
    for mode in range(4):
        Hm = H4gen(mode)
        tests = {
          "(H4 a4)^2 ~ H4(b4^2)": rel((Hm@a4)**2, Hm@(b4*b4)),
          "(H4 b4)^2 ~ H4(a4^2)": rel((Hm@b4)**2, Hm@(a4*a4)),
        }
        for k, dev in tests.items():
            print("   mode %d %-20s dev = %.2e" % (mode, k, dev))
