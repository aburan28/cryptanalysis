# Extract the duplication formula numerically: for each even half-integral characteristic m,
#   theta[m](0|tau)^2  =  sum_{alpha <= alpha'} c_{m, alpha,alpha'} * a_alpha * a_alpha'
# with a_alpha = theta[alpha/2; 0](0|tau) (the 16 level-2 constants), c independent of tau.
# Fit c from random tau, round to a simple lattice, verify on fresh tau.
import numpy as np, itertools

def thetavals(tau, N=9):
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    out = {}
    for mp in range(16):
        for mpp in range(16):
            a = np.array([(mp>>i)&1 for i in range(4)], dtype=float)/2.0
            b = np.array([(mpp>>i)&1 for i in range(4)], dtype=float)/2.0
            w = tau @ a; c0 = a @ (tau @ a)
            q = Q + 2.0*(grid @ w) + c0
            out[(mp,mpp)] = np.sum(np.exp(2j*np.pi*(grid @ b + a @ b)) * np.exp(1j*np.pi*q))
    return out

even_chars = [(mp,mpp) for mp in range(16) for mpp in range(16) if bin(mp&mpp).count('1')%2==0]
lvl2 = [(mp,0) for mp in range(16)]                      # the 16 first-kind constants a_alpha
mono = [(i,j) for i in range(16) for j in range(i,16)]   # 136 monomials a_i*a_j

def sample(seed):
    r = np.random.default_rng(seed)
    X = (r.uniform(-0.4,0.4,(4,4))+r.uniform(-0.4,0.4,(4,4)).T)/2
    Yd = np.diag(r.uniform(1.0,2.0,4))
    return X + 1j*Yd

K, K2 = 30, 8
A = np.zeros((K, len(mono)), dtype=complex)   # design: monomials
B = np.zeros((K, len(even_chars)), dtype=complex)  # targets theta[m]^2
A2 = np.zeros((K2, len(mono)), dtype=complex)
B2 = np.zeros((K2, len(even_chars)), dtype=complex)
for k in range(K+K2):
    th = thetavals(sample(1000+k))
    a = np.array([th[c] for c in lvl2])
    mono_vec = np.array([a[i]*a[j] for (i,j) in mono])
    row_t = np.array([th[c]**2 for c in even_chars])
    if k < K: A[k] = mono_vec; B[k] = row_t
    else: A2[k-K] = mono_vec; B2[k-K] = row_t
# least squares per target
C, res = np.zeros((len(even_chars), len(mono)), dtype=complex), []
for t in range(len(even_chars)):
    coef, *_ = np.linalg.lstsq(A, B[:,t], rcond=None)
    C[t] = coef
    pred = A @ coef
    res.append(np.max(np.abs(pred - B[:,t]))/np.max(np.abs(B[:,t])))
print("fit: max relative residual per target (30 samples): max over targets = %.2e" % max(res))
# verify on fresh samples
ver = []
for t in range(len(even_chars)):
    pred = A2 @ C[t]
    ver.append(np.max(np.abs(pred - B2[:,t]))/np.max(np.abs(B2[:,t])))
print("verify on 8 fresh tau: max relative error = %.2e" % max(ver))
# structure of the coefficients: magnitudes and count of nonzeros
mags = np.abs(C)
print("coefficient magnitudes: unique-ish values:", sorted(set(np.round(mags[mags>1e-9], 6)))[:12])
nz = (mags > 1e-9).sum(axis=1)
print("nonzeros per row: min %d max %d median %d" % (nz.min(), nz.max(), int(np.median(nz))))
np.save("dup_C.npy", C)
