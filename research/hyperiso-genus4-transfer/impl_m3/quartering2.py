# Vectorized validation of the quartering identities (genus 4, k=2, n=4):
#  (D2) Q[b] = sum_al V[al, b]      (b in (Z/4)^4, lifted b/2)
#  (D1) V[al, b] = (1/16) sum_be (-1)^{al.be} Q[(b+2be) mod 4]
# V[al,b] = Theta[al/2; b/2](0|tau)  (b/2 NOT reduced mod 1),  Q[b] = Theta[0; b/4](0|tau/4)
import numpy as np, itertools
def all_constants(tau, tau4, N=13, N4=13):
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Qg = np.einsum('ni,ij,nj->n', grid, tau, grid)
    V = {}
    for al in range(16):
        a = np.array([(al>>i)&1 for i in range(4)], float)/2
        w = tau @ a; c0 = a @ (tau @ a)
        q = Qg + 2.0*(grid @ w) + c0
        e = np.exp(1j*np.pi*q)
        for b4 in itertools.product(range(4), repeat=4):
            b = np.array(b4, float)/2
            V[(al, b4)] = np.sum(np.exp(2j*np.pi*(grid @ b + a @ b)) * e)
    grid4 = np.array(list(itertools.product(range(-N4,N4+1), repeat=4)), dtype=float)
    Qq = np.einsum('ni,ij,nj->n', grid4, tau4, grid4)
    e4 = np.exp(1j*np.pi*Qq)
    Q = {}
    for b4 in itertools.product(range(4), repeat=4):
        b = np.array(b4, float)/4
        Q[b4] = np.sum(np.exp(2j*np.pi*(grid4 @ b)) * e4)
    return V, Q
def sample(seed):
    r = np.random.default_rng(seed)
    A = r.uniform(-0.5,0.5,(4,4)); X = (A+A.T)/2
    return X + 1j*np.diag(r.uniform(1.2,2.4,4))
wD2 = wD1 = 0
for seed in (21,22,23,24):
    tau = sample(seed); V, Q = all_constants(tau, tau/4)
    for b4 in itertools.product(range(4), repeat=4):
        rhs = sum(V[(al,b4)] for al in range(16)); lhs = Q[b4]
        if abs(rhs) > 1e-9: wD2 = max(wD2, abs(lhs-rhs)/abs(rhs))
    for al in range(16):
        for b4 in itertools.product(range(4), repeat=4):
            rhs = 0
            for be in range(16):
                sgn = (-1)**bin(al & be).count('1')
                b2 = tuple((b4[i] + 2*((be>>i)&1)) % 4 for i in range(4))
                rhs += sgn * Q[b2]
            rhs /= 16
            lhs = V[(al,b4)]
            if abs(rhs) > 1e-9: wD1 = max(wD1, abs(lhs-rhs)/abs(rhs))
    print("seed %d: cumulative (D2) %.2e ; (D1) %.2e" % (seed, wD2, wD1))
print("VERDICT: D2 %s ; D1 %s" % ("VALIDATED" if wD2<1e-9 else "FAILS", "VALIDATED" if wD1<1e-9 else "FAILS"))
