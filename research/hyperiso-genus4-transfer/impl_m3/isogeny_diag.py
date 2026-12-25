# Diagnostic: if b^2 = c * D * H * a^2 with FIXED diagonal phases D (|D_chi|=1) and scalar c,
# then R_chi = b_chi^2/(H a^2)_chi must equal c*D_chi -> constant modulus across chi and IDENTICAL
# (up to the scalar c) across different tau. Check cross-tau stability of the ratio pattern.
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
def pattern(seed):
    r = np.random.default_rng(seed)
    A = r.uniform(-0.5,0.5,(4,4)); X = (A+A.T)/2
    tau = X + 1j*np.diag(r.uniform(1.4,2.6,4))
    a = lvl2_null(tau); b = lvl2_null(tau/2)
    R = (b*b) / (Hm @ (a*a))
    return R / R[0], a, b     # normalize by R_0; pattern should be tau-independent
R1,_,_ = pattern(31); R2,_,_ = pattern(32); R3,_,_ = pattern(33)
print("R/R0 pattern (seed 31):"); print(np.round(R1, 4))
print("cross-tau stability: max |R2-R1| = %.2e , max |R3-R1| = %.2e" % (np.max(np.abs(R2-R1)), np.max(np.abs(R3-R1))))
print("moduli (seed 31):", np.round(np.abs(R1), 4))
