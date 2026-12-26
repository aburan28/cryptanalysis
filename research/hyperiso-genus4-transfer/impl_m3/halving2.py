# Vectorized test of the Cosset-Robert halving displays (genus 4).
import numpy as np, itertools
def theta_all(tau, N=9):
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    out = {}
    for mp in range(16):
        a = np.array([(mp>>i)&1 for i in range(4)], dtype=float)/2.0
        w = tau @ a; c0 = a @ (tau @ a)
        q = Q + 2.0*(grid @ w) + c0
        e = np.exp(1j*np.pi*q)
        for mpp in range(16):
            b = np.array([(mpp>>i)&1 for i in range(4)], dtype=float)/2.0
            out[(mp,mpp)] = np.sum(np.exp(2j*np.pi*(grid @ b + a @ b)) * e)
    return out
def sample(seed):
    r = np.random.default_rng(seed)
    X = (r.uniform(-0.5,0.5,(4,4))+r.uniform(-0.5,0.5,(4,4)).T)/2
    return X + 1j*np.diag(r.uniform(1.0,2.5,4))
def bitadd(x, y):  # add half-characteristics mod 1, return int key
    return (x ^ y)
print("== (D2) theta[(0,b)](t/2)*theta[(0,0)](t/2) = sum_{alpha} theta[(alpha,b)](t)^2 ==")
for seed in (7,8,9,10):
    tau = sample(seed); T = theta_all(tau); H = theta_all(tau/2)
    worst = 0
    for b in range(16):
        rhs = sum(T[(al, b)]**2 for al in range(16))
        lhs = H[(0, b)] * H[(0,0)]
        if abs(rhs) > 1e-12: worst = max(worst, abs(lhs-rhs)/abs(rhs))
    print("  seed %d: max rel dev = %.2e" % (seed, worst))
print("== (D1-A) 16*theta[(a,b)](t) = sum_beta (-1)^{4a.b} theta[(b^beta,0)](t/2)*theta[(beta,0)](t/2) ==")
for seed in (7,8):
    tau = sample(seed); T = theta_all(tau); H = theta_all(tau/2)
    worst = 0; wc = None
    for a in range(16):
        for b in range(16):
            rhs = 0
            for be in range(16):
                sgn = (-1)**(bin(a & be).count('1'))     # 4*(a.be) mod 2 = parity of a&be
                rhs += sgn * H[(bitadd(b, be), 0)] * H[(be, 0)]
            lhs = 16*T[(a, b)]
            if abs(rhs) > 1e-12 and abs(lhs-rhs)/abs(rhs) > worst:
                worst = abs(lhs-rhs)/abs(rhs); wc = (a,b,lhs,rhs)
    print("  seed %d: max rel dev = %.2e" % (seed, worst))
print("== (D1-C) 16*theta[(a,b)](t) = sum_beta (-1)^{4a.b} theta[(b^beta, b)](t/2)*theta[(beta, 0)](t/2) ==")
for seed in (7,):
    tau = sample(seed); T = theta_all(tau); H = theta_all(tau/2)
    worst = 0
    for a in range(16):
        for b in range(16):
            rhs = 0
            for be in range(16):
                sgn = (-1)**(bin(a & be).count('1'))
                rhs += sgn * H[(bitadd(b, be), b)] * H[(be, 0)]
            lhs = 16*T[(a, b)]
            if abs(rhs) > 1e-12: worst = max(worst, abs(lhs-rhs)/abs(rhs))
    print("  seed %d: max rel dev = %.2e" % (seed, worst))
