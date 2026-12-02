import json, itertools as it, numpy as np, sys, pickle
from scipy.optimize import least_squares
sys.path.insert(0, "core"); import theta_maps as T, schottky as SCH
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
def Jratio(V):
    pis = []
    for cs in SCH.COSETS:
        p = 1.0+0j
        for (al, be) in cs: p *= V[al][be]
        pis.append(p)
    p1, p2, p3 = pis; J = p1*p1+p2*p2+p3*p3-2*(p1*p2+p1*p3+p2*p3)
    sc = max(abs(p) for p in pis)**2
    return abs(J)/sc, [abs(p) for p in pis]
def fit(t, restarts=2500, seed=7, box=3.0):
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
w1 = "T_22 T_33 T_02 Dshear03 T_13"          # walk step-1 word (forward table)
tauA = act(gamma_of(w1.split(" ")), tau) / 2      # step-1 state in the isogeny-formula basis
print("A (formula basis) Im eig:", np.round(np.sort(np.linalg.eigvalsh(tauA.imag)), 3), flush=True)
hit = "T_33 T_03 S Dshear02"                  # one of the 8 genuine hits
t = act(gamma_of(hit.split(" ")), tauA) / 2
th = theta_all(t, 16); mx = max(abs(x) for x in th.values())
V = [[th[(al, be)]/mx if bin(al & be).count('1') % 2 == 0 else 0 for be in range(16)] for al in range(16)]
r, pis = Jratio(V)
nz = sum(1 for al in range(16) for be in range(16) if T.parity(al, be) == 0 and abs(V[al][be]) > 1e-9)
zeros = {k for k, v in th.items() if abs(v) < 1e-9*mx}
per = [sum(1 for c in cs if c in zeros) for cs in SCH.COSETS]
print("hit '%s': J ratio %.2e ; nz %d ; zeros/coset %s ; |pi| %s" % (hit, r, nz, per, ["%.1e" % x for x in pis]), flush=True)
v = np.sort(np.array([abs(x)**4 for x in th.values()])); v = v[v > 1e-11*mx**4]
if len(v) == 126:
    b = fit(v, 2500, 11, 3.0)
    print("inverse Thomae: cost %.3e" % b[0], flush=True)
    if b[0] < 1e-7: print("RECOVERED curve branch points:", np.round(np.concatenate([[0,1], b[1][:7]+1j*b[1][7:]]), 8))
