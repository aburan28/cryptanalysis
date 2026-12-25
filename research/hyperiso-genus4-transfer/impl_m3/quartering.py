# Validate the derived level-(2,2) <-> level-4 quartering identities (k=2, n=4, genus 4):
#  (D2)  Theta[0; b/4](0|Omega/4)          = sum_{alpha in (Z/2)^4} Theta[alpha/2; b/2](0|Omega)   [b in (Z/4)^4, b/2 LIFTED, not mod 1]
#  (D1)  Theta[alpha/2; b/2](0|Omega)      = (1/16) sum_{beta in (Z/2)^4} (-1)^{alpha.beta} Theta[0; (b+2beta)/4](0|Omega/4)
import numpy as np, itertools
def theta_gen(a, b, tau, N):
    a = np.asarray(a, float); b = np.asarray(b, float)
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    w = tau @ a; c0 = a @ (tau @ a)
    q = Q + 2.0*(grid @ w) + c0
    return np.sum(np.exp(2j*np.pi*(grid @ b + a @ b)) * np.exp(1j*np.pi*q))
def sample(seed):
    r = np.random.default_rng(seed)
    X = (r.uniform(-0.5,0.5,(4,4))+r.uniform(-0.5,0.5,(4,4)).T)/2
    return X + 1j*np.diag(r.uniform(1.2,2.4,4))   # Im/4 >= 0.3 -> N=12 ok
bits = lambda m, g=4: np.array([(m>>i)&1 for i in range(g)], float)
worstD2 = 0; worstD1 = 0
for seed in (21, 22, 23):
    tau = sample(seed); tau4 = tau/4
    # quarter-level constants Q[b4] for b4 in (Z/4)^4  (a=0, b=b4/4, period tau/4)
    Q = {}
    for b4 in itertools.product(range(4), repeat=4):
        Q[b4] = theta_gen(np.zeros(4), np.array(b4, float)/4, tau4, N=12)
    # half-integral constants at tau with LIFTED second characteristic b/2 (b in 0..3 -> b/2 in 0..1.5)
    V = {}
    for al in range(16):
        for b4 in itertools.product(range(4), repeat=4):
            V[(al, b4)] = theta_gen(bits(al)/2, np.array(b4, float)/2, tau, N=8)
    # (D2)
    for b4 in itertools.product(range(4), repeat=4):
        rhs = sum(V[(al, b4)] for al in range(16))
        lhs = Q[b4]
        if abs(rhs) > 1e-10: worstD2 = max(worstD2, abs(lhs-rhs)/abs(rhs))
    # (D1)
    for al in range(16):
        for b4 in itertools.product(range(4), repeat=4):
            rhs = 0
            for be in range(16):
                sgn = (-1)**bin(al & be).count('1')
                b2 = tuple((b4[i] + 2*((be>>i)&1)) % 4 for i in range(4))
                rhs += sgn * Q[b2]
            rhs /= 16
            lhs = V[(al, b4)]
            if abs(rhs) > 1e-10: worstD1 = max(worstD1, abs(lhs-rhs)/abs(rhs))
    print("seed %d: (D2) max rel dev = %.2e ; (D1) max rel dev = %.2e" % (seed, worstD2, worstD1))
print("VERDICT: D2 %s ; D1 %s" % ("VALIDATED" if worstD2 < 1e-9 else "FAILS", "VALIDATED" if worstD1 < 1e-9 else "FAILS"))
