# Test the Cosset-Robert Sec. 5 halving displays numerically (genus 4):
#  (D2)  theta[(0,b)](0|tau/2) * theta[(0,0)](0|tau/2)  =  sum_{alpha in {0,1/2}^4} theta[(alpha,b)](0|tau)^2
#  (D1-readings) 2^g * theta[(a,b)](0|tau)  =  sum_{beta} (-1)^{4 a.beta} theta[(b+beta,0)](0|tau/2)*theta[(beta,0)](0|tau/2)   [A]
#                 and variants
import numpy as np, itertools
def theta1(a, b, tau, N=9):
    a = np.asarray(a, float); b = np.asarray(b, float)
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    w = tau @ a; c0 = a @ (tau @ a)
    q = Q + 2.0*(grid @ w) + c0
    return np.sum(np.exp(2j*np.pi*(grid @ b + a @ b)) * np.exp(1j*np.pi*q))
half = [np.array([(m>>i)&1 for i in range(4)], float)/2 for m in range(16)]  # 16 half-characteristics
zero = np.zeros(4)
def sample(seed):
    r = np.random.default_rng(seed)
    X = (r.uniform(-0.5,0.5,(4,4))+r.uniform(-0.5,0.5,(4,4)).T)/2
    return X + 1j*np.diag(r.uniform(1.0,2.5,4))
print("== (D2) theta[(0,b)](t/2)*theta[(0,0)](t/2) = sum_alpha theta[(alpha,b)](t)^2 ==")
for seed in (7, 8, 9):
    tau = sample(seed); th = tau/2
    L = theta1(zero, zero, th)
    worst = 0
    for b in half:
        rhs = sum(theta1(al, b, tau)**2 for al in half)
        lhs = theta1(zero, b, th) * L
        worst = max(worst, abs(lhs-rhs)/max(abs(rhs), 1e-300))
    print("  seed %d: max relative deviation over 16 b's = %.2e" % (seed, worst))
print("== (D1-A) 16*theta[(a,b)](t) = sum_beta (-1)^{4a.beta} theta[(b+beta,0)](t/2)*theta[(beta,0)](t/2) ==")
for seed in (7, 8):
    tau = sample(seed); th = tau/2
    worst = 0; wcase = None
    for a in half:
        for b in half:
            rhs = 0
            for be in half:
                sgn = (-1)**int(4*np.dot(a, be) % 2)
                rhs += sgn * theta1((b+be) % 1, zero, th) * theta1(be, zero, th)
            lhs = 16*theta1(a, b, tau)
            if abs(rhs) > 1e-12 and abs(lhs-rhs)/abs(rhs) > worst:
                worst = abs(lhs-rhs)/abs(rhs); wcase = (a, b, lhs, rhs)
    print("  seed %d: max relative deviation = %.2e" % (seed, worst))
print("== (D1-B) 16*theta[(a,b)](t) = sum_beta (-1)^{4a.beta} theta[(b+beta, a)](t/2)? unlikely; test theta[(a, b+beta)](t/2)*theta[(0,beta)] variant ==")
for seed in (7,):
    tau = sample(seed); th = tau/2
    worst = 0
    for a in half:
        for b in half:
            rhs = 0
            for be in half:
                sgn = (-1)**int(4*np.dot(a, be) % 2)
                rhs += sgn * theta1(a, (b+be) % 1, th) * theta1(zero, be, th)
            lhs = 16*theta1(a, b, tau)
            if abs(rhs) > 1e-12: worst = max(worst, abs(lhs-rhs)/abs(rhs))
    print("  seed %d: max relative deviation = %.2e" % (seed, worst))
