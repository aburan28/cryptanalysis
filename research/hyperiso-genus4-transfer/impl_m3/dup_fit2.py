import numpy as np, itertools
NEED = None
def thetavals(tau, chars, N=7):
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    out = np.empty(len(chars), dtype=complex)
    for k,(mp,mpp) in enumerate(chars):
        a = np.array([(mp>>i)&1 for i in range(4)], dtype=float)/2.0
        b = np.array([(mpp>>i)&1 for i in range(4)], dtype=float)/2.0
        w = tau @ a; c0 = a @ (tau @ a)
        q = Q + 2.0*(grid @ w) + c0
        out[k] = np.sum(np.exp(2j*np.pi*(grid @ b + a @ b)) * np.exp(1j*np.pi*q))
    return out
even_chars = [(mp,mpp) for mp in range(16) for mpp in range(16) if bin(mp&mpp).count('1')%2==0]
lvl2 = [(mp,0) for mp in range(16)]
mono = [(i,j) for i in range(16) for j in range(i,16)]
chars = sorted(set(even_chars) | set(lvl2))
def sample(seed):
    r = np.random.default_rng(seed)
    A = r.uniform(-0.6,0.6,(4,4)); X = (A+A.T)/2
    Yd = np.diag(r.uniform(0.8,3.0,4))
    return X + 1j*Yd
K, K2 = 200, 12
A = np.zeros((K, len(mono)), dtype=complex); B = np.zeros((K, len(even_chars)), dtype=complex)
A2 = np.zeros((K2, len(mono)), dtype=complex); B2 = np.zeros((K2, len(even_chars)), dtype=complex)
sc = np.zeros(K+K2)
for k in range(K+K2):
    th = thetavals(sample(2000+k), chars)
    d = {c: th[i] for i, c in enumerate(chars)}
    a = np.array([d[c] for c in lvl2])
    s = np.max(np.abs(a))**2
    mv = np.array([a[i]*a[j] for (i,j) in mono]) / s
    tv = np.array([d[c]**2 for c in even_chars]) / s
    if k < K: A[k] = mv; B[k] = tv
    else: A2[k-K] = mv; B2[k-K] = tv
C = np.zeros((len(even_chars), len(mono)), dtype=complex)
res = []
for t in range(len(even_chars)):
    coef, *_ = np.linalg.lstsq(A, B[:,t], rcond=None)
    C[t] = coef
    res.append(np.max(np.abs(A@coef - B[:,t])))
print("OVERDETERMINED fit (200 samples, 136 unknowns): max training residual = %.2e (rows scaled to ~1)" % max(res))
ver = [np.max(np.abs(A2@C[t] - B2[:,t])) for t in range(len(even_chars))]
print("verify on 12 fresh tau: max error = %.2e  -> %s" % (max(ver), "LINEAR DUPLICATION FORMULA EXISTS" if max(ver) < 1e-8 else "no universal linear formula"))
mags = np.abs(C); nz = (mags > 1e-7).sum(axis=1)
print("nonzeros per row: min %d max %d ; |c| values (rounded 1e-3): %s" % (nz.min(), nz.max(), sorted(set(np.round(mags[mags>1e-7],3)))[:10]))
np.save("dup_C.npy", C)
