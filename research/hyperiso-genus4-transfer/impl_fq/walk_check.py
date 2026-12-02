import json, itertools as it, numpy as np, sys, pickle, time
sys.path.insert(0, "core"); import theta_maps as T, schottky as SCH
from scipy.optimize import least_squares
PAIRS = list(it.combinations(range(9), 2)); PIDX = {p: i for i, p in enumerate(PAIRS)}
SUBS = list(it.combinations(range(9), 4)); MM = np.zeros((126, 36))
for k, S in enumerate(SUBS):
    Sc = [i for i in range(9) if i not in S]
    for (i, j) in it.combinations(S, 2): MM[k, PIDX[(i, j)]] = 1
    for (i, j) in it.combinations(Sc, 2): MM[k, PIDX[(i, j)]] = 1
def logW(A):
    ld = np.array([np.log(abs(A[i] - A[j])) for (i, j) in PAIRS]); return MM @ ld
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
def fit_hyper(t, restarts=1500, seed=5, box=3.0):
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
def lift16(V16):
    V = [[None]*256 for _ in range(16)]
    for al in range(16):
        for k4 in range(256):
            bpr, kdiv = T.bpr_of(k4), T.kdiv_of(k4)
            V[al][k4] = V16[al][bpr] if not T.dot_parity(al, kdiv) else -V16[al][bpr]
    return V
def step_c(V16, word, Pw, Ew, eps):
    V = lift16(V16)
    flat = [V[i//256][i%256] for i in range(4096)]
    Vg = [[np.exp(2j*np.pi*(int(Ew[i*256+j]) % 8)/8) * flat[int(Pw[i*256+j])] for j in range(256)] for i in range(16)]
    a = [Vg[al][0] for al in range(16)]
    D = [sum(a[e]*a[al ^ e] for e in range(16)) for al in range(16)]
    if any(abs(x) < 1e-300 for x in D): return None, None
    rts = [np.sqrt(D[al]/D[0]) for al in range(16)]
    k4b = [T.k4_of(bp, 0) for bp in range(16)]
    M = [[sum(Vg[al ^ e][k4b[bp]]*Vg[e][k4b[bp]] for e in range(16)) for bp in range(16)] for al in range(16)]
    Vp = [[0j]*16 for _ in range(16)]
    for al in range(16):
        bal = rts[al] if al == 0 or eps[al-1] == 1 else -rts[al]
        for bp in range(16):
            if T.parity(al, bp) == 0: Vp[al][bp] = M[al][bp]/bal
    return Vp, D
def Jratio(V):
    pis = []
    for cs in SCH.COSETS:
        p = 1.0+0j
        for (al, be) in cs: p *= V[al][be]
        pis.append(p)
    p1, p2, p3 = pis; J = p1*p1+p2*p2+p3*p3-2*(p1*p2+p1*p3+p2*p3)
    sc = max(abs(p) for p in pis)**2
    return abs(J)/sc if sc > 0 else float('inf')
d = json.load(open("../impl_m3/g4_data.json"))
tau = np.array([[complex(s.replace(" ", "").replace("+-", "-")) for s in row] for row in d["omega"]])
TH = theta_all(tau, 14); V16 = [[TH[(al, be)]/TH[(0, 0)] if (bin(al & be).count('1') % 2 == 0) else 0 for be in range(16)] for al in range(16)]
WORDS = pickle.load(open("lagrangian_words_py.pkl", "rb")); by_word = {" ".join(w): key for key, (w, P, E) in WORDS.items()}
epslist = pickle.load(open("walk_eps.pkl", "rb"))
words = ["T_22 T_33 T_02 Dshear03 T_13", "T_00 T_22 T_33 T_12 T_13 S", "T_11 T_03 S T_11 T_01", "T_02 S Dshear03", "T_00 T_11 T_22 S T_01 Dshear03"]
V = V16
for i, w in enumerate(words):
    key = by_word[w]; _, Pw, Ew = WORDS[key]
    eps = epslist[i][0]
    V, D = step_c(V, w, Pw, Ew, eps)
    if V is None: print("step %d: D vanishes" % (i+1)); break
    r = Jratio(V)
    nz = sum(1 for al in range(16) for be in range(16) if T.parity(al, be) == 0 and abs(V[al][be]) > 1e-9)
    print("step %d: |J|/max|pi|^2 = %.3e ; nz = %d" % (i+1, r, nz), flush=True)
    if abs(r) < 1e-6 or abs(r) > 1e-3:
        pass
    if i+1 in (2, 4):
        # inverse Thomae on |V|^4
        t = np.sort(np.array([abs(V[al][be])**4 for al in range(16) for be in range(16) if T.parity(al, be) == 0 and abs(V[al][be]) > 1e-12]))
        if len(t) == 126:
            b = fit_hyper(t, 2000, 5+i, 3.0)
            print("   inverse Thomae: cost %.3e" % b[0], flush=True)
            if b[0] < 1e-7: print("   branch points:", np.round(np.concatenate([[0,1], b[1][:7]+1j*b[1][7:]]), 6))
        else: print("   inverse Thomae: 126 values expected, got", len(t))
