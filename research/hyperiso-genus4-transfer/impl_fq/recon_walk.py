# Stream 2: inverse Thomae on the walk's step-2 candidate state (composed tau_2 = (g2 g1 tau)/4).
import json, itertools as it, numpy as np, sys, pickle
from scipy.optimize import least_squares
sys.path.insert(0, "core"); import theta_maps as T
src = open("verify_kernel.py").read(); exec(src[:src.index("def theta_consts")])
PAIRS = list(it.combinations(range(9), 2)); PIDX = {p: i for i, p in enumerate(PAIRS)}
SUBS = list(it.combinations(range(9), 4)); MM = np.zeros((126, 36))
for k, S in enumerate(SUBS):
    Sc = [i for i in range(9) if i not in S]
    for (i, j) in it.combinations(S, 2): MM[k, PIDX[(i, j)]] = 1
    for (i, j) in it.combinations(Sc, 2): MM[k, PIDX[(i, j)]] = 1
def logW(A):
    ld = np.array([np.log(abs(A[i] - A[j])) for (i, j) in PAIRS]); return MM @ ld
def act(g, tp):
    A = g[:4,:4].astype(float); B = g[:4,4:].astype(float); C = g[4:,:4].astype(float); D = g[4:,4:].astype(float)
    return (A @ tp + B) @ np.linalg.inv(C @ tp + D)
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
def fit(t, restarts=2500, seed=5, box=3.0):
    lt = np.sort(np.log(t))
    def resid(x):
        A = np.concatenate([[0.0, 1.0], x[:7] + 1j*x[7:]])
        r = np.sort(logW(A)) - lt; return r - r.mean()
    rng = np.random.default_rng(seed); best = None
    for i in range(restarts):
        x0 = rng.uniform(-box, box, 14)
        try: sol = least_squares(resid, x0, method="lm", max_nfev=500, ftol=1e-14, xtol=1e-14)
        except Exception: continue
        c = np.sqrt(np.mean(sol.fun**2))
        if best is None or c < best[0]: best = (c, sol.x)
        if best[0] < 1e-10: break
    return best
words = ["T_22 T_33 T_02 Dshear03 T_13", "T_00 T_22 T_33 T_12 T_13 S"]
t = tau
for w in words:
    t = act(gamma_of(w.split(" ")), t) / 2
th = theta_all(t, 18); mx = max(abs(x) for x in th.values())
v = np.sort(np.array([abs(x)**4 for x in th.values()])); v = v[v > 1e-11*mx**4]
print("step-2 composed state: %d nonzero |theta|^4 values (of 136 even); log-range %.1f" % (len(v), np.log(v.max()/v.min())), flush=True)
if len(v) == 126:
    b = fit(v, 3000, 7, 3.0)
    print("inverse Thomae on the step-2 candidate: cost %.3e" % b[0], flush=True)
    if b[0] < 1e-7:
        print("  RECOVERED:", np.round(np.concatenate([[0, 1], b[1][:7] + 1j*b[1][7:]]), 8))
else:
    print("  not 126 values - state has extra vanishing; skip fit", flush=True)
