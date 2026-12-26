# Independent spot-check of impl_m5's (DUP) and (M) relations (genus 4, standard kernel tau -> tau/2):
#  (DUP)  V'[al,beta']^2 = sum_eps (-1)^{beta'.(al xor eps)} a_eps a_{al xor eps}
#  (M)    V'[al,0] V'[al,beta'] = sum_eps V[al xor eps, beta'] V[eps, beta']
import numpy as np, itertools as it
def th(a, b, tau, N=12):
    a = np.asarray(a, float); b = np.asarray(b, float)
    grid = np.array(list(it.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    w = tau @ a; c0 = a @ (tau @ a)
    q = Q + 2.0*(grid @ w) + c0
    return np.sum(np.exp(2j*np.pi*(grid @ b + a @ b)) * np.exp(1j*np.pi*q))
half = lambda m: np.array([(m>>i)&1 for i in range(4)], float)/2
zero4 = np.zeros(4)
xor = lambda x, y: x ^ y
dot = lambda x, y: bin(x & y).count('1') % 2
for seed in (81, 82, 83):
    r = np.random.default_rng(seed)
    A = r.uniform(-0.5,0.5,(4,4)); X = (A+A.T)/2
    tau = X + 1j*np.diag(r.uniform(1.4,2.6,4))
    a  = {e: th(half(e), zero4, tau) for e in range(16)}
    V  = {(al, be): th(half(al), half(be), tau) for al in range(16) for be in range(16)}
    Vp = {(al, be): th(half(al), half(be), tau/2) for al in range(16) for be in range(16)}
    worstDUP = worstM = 0
    for al in range(16):
        for bp in range(16):
            rhs = sum(((-1)**dot(bp, xor(al, e))) * a[e] * a[xor(al, e)] for e in range(16))
            if abs(rhs) > 1e-9:
                worstDUP = max(worstDUP, abs(Vp[(al,bp)]**2 - rhs)/abs(rhs))
    for al in range(16):
        for bp in range(16):
            M = sum(V[(xor(al, e), bp)] * V[(e, bp)] for e in range(16))
            if abs(M) > 1e-9:
                worstM = max(worstM, abs(Vp[(al,0)]*Vp[(al,bp)] - M)/abs(M))
    # control for DUP: drop the sign factor
    wc = 0
    for al in range(16):
        for bp in range(16):
            rhs = sum(a[e]*a[xor(al,e)] for e in range(16))
            if abs(rhs) > 1e-9: wc = max(wc, abs(Vp[(al,bp)]**2 - rhs)/abs(rhs))
    print("seed %d: (DUP) max dev %.2e ; (M) max dev %.2e ; control (no sign) %.2e" % (seed, worstDUP, worstM, wc))
