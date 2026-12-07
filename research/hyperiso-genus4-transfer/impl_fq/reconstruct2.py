import json, itertools as it, numpy as np, sys, time
from scipy.optimize import least_squares
sys.path.insert(0, "core"); import theta_maps as T
def W_values(A):
    n = 9; out = np.empty(126); k = 0
    for S in it.combinations(range(n), 4):
        Sc = [i for i in range(n) if i not in S]; w = 1.0+0j
        for i in range(4):
            for j in range(i+1, 4): w *= (A[S[i]] - A[S[j]])
        for i in range(5):
            for j in range(i+1, 5): w *= (A[Sc[i]] - A[Sc[j]])
        out[k] = abs(w); k += 1
    return out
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
def fit_real(t, restarts, seed, box):
    lt = np.log(t)
    def resid(x):
        A = np.concatenate([[0.0, 1.0], x[:7] + 0j]) if False else np.concatenate([[0.0, 1.0], np.array(x[:7], dtype=complex)])
        r = np.log(np.sort(W_values(A))) - lt
        return r - r.mean()
    rng = np.random.default_rng(seed); best = None
    for i in range(restarts):
        x0 = rng.uniform(-box, box, 7)
        try: sol = least_squares(resid, x0, method="lm", max_nfev=2000, ftol=1e-15, xtol=1e-15)
        except Exception: continue
        c = np.sqrt(np.mean(sol.fun**2))
        if best is None or c < best[0]: best = (c, sol.x)
        if best[0] < 1e-12: break
    return best
def fit_complex(t, restarts, seed, box):
    lt = np.log(t)
    def resid(x):
        A = np.concatenate([[0.0, 1.0], x[:7] + 1j*x[7:]])
        r = np.log(np.sort(W_values(A))) - lt
        return r - r.mean()
    rng = np.random.default_rng(seed); best = None
    for i in range(restarts):
        x0 = rng.uniform(-box, box, 14)
        try: sol = least_squares(resid, x0, method="lm", max_nfev=2000, ftol=1e-15, xtol=1e-15)
        except Exception: continue
        c = np.sqrt(np.mean(sol.fun**2))
        if best is None or c < best[0]: best = (c, sol.x)
        if best[0] < 1e-12: break
    return best
src = open("verify_kernel.py").read(); exec(src[:src.index("def theta_consts")])
w = "Dshear01 T_22 S T_03 T_22"; G = gamma_of(w.split(" ")); Gt = G.T
KR = [np.concatenate([Gt[:4, i], Gt[4:, i]]) for i in range(4)]
tp, Gm = quotient_period(KR)
th = theta_all(tp, 14); t = target(th)
print("target: 126 values, log-range %.1f" % (np.log(t.max()/t.min())))
t0 = time.time(); br = fit_real(t, 3000, 7, 3.0); print("REAL fit: cost %.3e (%.0fs)" % (br[0], time.time()-t0))
if br[0] < 1e-6:
    A = np.concatenate([[0.0, 1.0], br[1]]); print("recovered (real):", np.round(A, 8))
else:
    t0 = time.time(); bc = fit_complex(t, 3000, 11, 3.0); print("COMPLEX fit: cost %.3e (%.0fs)" % (bc[0], time.time()-t0))
    if bc[0] < 1e-6:
        A = np.concatenate([[0.0, 1.0], bc[1][:7] + 1j*bc[1][7:]]); print("recovered (complex):", np.round(A, 8))
