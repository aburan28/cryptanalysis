import itertools as it, numpy as np, sys, time
from scipy.optimize import least_squares
sys.path.insert(0, "core"); import theta_maps as T
# pair index map for 9 points
PAIRS = list(it.combinations(range(9), 2)); PIDX = {p: i for i, p in enumerate(PAIRS)}
SUBS = list(it.combinations(range(9), 4))
M = np.zeros((126, 36))
for k, S in enumerate(SUBS):
    Sc = [i for i in range(9) if i not in S]
    for (i, j) in it.combinations(S, 2): M[k, PIDX[(i, j)]] = 1
    for (i, j) in it.combinations(Sc, 2): M[k, PIDX[(i, j)]] = 1
def logW(A):
    # A: 9 complex points; returns the 126 log|W_S| (vectorized)
    Z = np.array([[abs(A[i] - A[j]) for j in range(9)] for i in range(9)])
    ld = np.array([np.log(Z[i, j]) for (i, j) in PAIRS])
    return M @ ld
def theta_all(tp, N):
    grid = np.array(list(it.product(range(-N, N+1), repeat=4)), float)
    Q = np.einsum('ni,ij,nj->n', grid, tp, grid); out = {}
    for al in range(16):
        av = np.array([(al >> i) & 1 for i in range(4)], float)/2
        q = Q + 2*(grid @ (tp @ av)) + av @ (tp @ av)
        for be in range(16):
            if bin(al & be).count('1') % 2: continue
            bv = np.array([(be >> i) & 1 for i in range(4)], float)/2
            out[(al, be)] = np.sum(np.exp(1j*np.pi*q)*np.exp(2j*np.pi*(grid @ bv + av @ bv)))
    return out
def target(theta):
    v = np.sort(np.array([abs(x)**4 for x in theta.values()])); m = v.max()
    return v[v > 1e-11*m]
def fit(t, restarts, seed, box, real=True):
    lt = np.sort(np.log(t))
    if real:
        def resid(x):
            A = np.concatenate([[0.0, 1.0], x])      # 9 real points; points 0,1 fixed
            r = np.sort(logW(A.astype(complex))) - lt
            return r - r.mean()
        n = 7
    else:
        def resid(x):
            A = np.concatenate([[0.0, 1.0], x[:7] + 1j*x[7:]])
            r = np.sort(logW(A)) - lt
            return r - r.mean()
        n = 14
    rng = np.random.default_rng(seed); best = None; t0 = time.time()
    for i in range(restarts):
        x0 = rng.uniform(-box, box, n)
        try: sol = least_squares(resid, x0, method="lm", max_nfev=600, ftol=1e-14, xtol=1e-14)
        except Exception: continue
        c = np.sqrt(np.mean(sol.fun**2))
        if best is None or c < best[0]:
            best = (c, sol.x)
        if best[0] < 1e-11: break
    return best, time.time()-t0
src = open("verify_kernel.py").read(); exec(src[:src.index("def theta_consts")])
w = "Dshear01 T_22 S T_03 T_22"; G = gamma_of(w.split(" ")); Gt = G.T
KR = [np.concatenate([Gt[:4, i], Gt[4:, i]]) for i in range(4)]
tp, Gm = quotient_period(KR)
th = theta_all(tp, 14); t = target(th)
print("target 126 values, log-range %.1f" % (np.log(t.max()/t.min())), flush=True)
b, dt = fit(t, 1500, 7, 3.0, real=True); print("REAL: cost %.3e in %.0fs" % (b[0], dt), flush=True)
if b[0] < 1e-7: print("  recovered:", np.round(np.concatenate([[0, 1], b[1]]), 8))
else:
    b2, dt2 = fit(t, 1500, 11, 3.0, real=False); print("COMPLEX: cost %.3e in %.0fs" % (b2[0], dt2), flush=True)
    if b2[0] < 1e-7: print("  recovered:", np.round(np.concatenate([[0, 1], b2[1][:7] + 1j*b2[1][7:]]), 8))
