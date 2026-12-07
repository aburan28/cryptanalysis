import json, itertools as it, numpy as np, sys, time, pickle
from scipy.optimize import least_squares
sys.path.insert(0, "core"); import theta_maps as T
PAIRS = list(it.combinations(range(9), 2)); PIDX = {p: i for i, p in enumerate(PAIRS)}
SUBS = list(it.combinations(range(9), 4)); M = np.zeros((126, 36))
for k, S in enumerate(SUBS):
    Sc = [i for i in range(9) if i not in S]
    for (i, j) in it.combinations(S, 2): M[k, PIDX[(i, j)]] = 1
    for (i, j) in it.combinations(Sc, 2): M[k, PIDX[(i, j)]] = 1
def logW(A):
    ld = np.array([np.log(abs(A[i] - A[j])) for (i, j) in PAIRS])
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
def fit(t, restarts, seed, box, real):
    lt = np.sort(np.log(t))
    if real:
        def resid(x):
            A = np.concatenate([[0.0, 1.0], x]).astype(complex)
            r = np.sort(logW(A)) - lt; return r - r.mean()
        n = 7
    else:
        def resid(x):
            A = np.concatenate([[0.0, 1.0], x[:7] + 1j*x[7:]])
            r = np.sort(logW(A)) - lt; return r - r.mean()
        n = 14
    rng = np.random.default_rng(seed); best = None
    for i in range(restarts):
        x0 = rng.uniform(-box, box, n)
        try: sol = least_squares(resid, x0, method="lm", max_nfev=600, ftol=1e-14, xtol=1e-14)
        except Exception: continue
        c = np.sqrt(np.mean(sol.fun**2))
        if best is None or c < best[0]: best = (c, sol.x)
        if best[0] < 1e-11: break
    return best
def target(theta):
    v = np.sort(np.array([abs(x)**4 for x in theta.values()])); mx = v.max()
    return v[v > 1e-11*mx]
# (a) inverse Thomae on curve 2
d = json.load(open("../impl_m3/g4b_data.json"))
tau2 = np.array([[complex(s.replace(" ", "").replace("+-", "-")) for s in row] for row in d["omega"]])
t = target(theta_all(tau2, 14)); b = fit(t, 2000, 3, 3.0, True)
print("curve 2 self-test: cost %.2e" % b[0], " -> ", np.round(np.concatenate([[0,1], b[1]]), 6) if b[0] < 1e-7 else "")
# (b) pipeline vs explicit quotient for the triple word (magnitudes)
src = open("verify_kernel.py").read(); exec(src[src.index("d = json.load"):src.index("def theta_consts")])
WORDS = pickle.load(open("lagrangian_words_rev.pkl", "rb")); by_word = {" ".join(w): key for key, (w, P, E) in WORDS.items()}
def pipeline_mags(word):
    key = by_word[word]; w, Pw, Ew = WORDS[key]
    V = [[None]*256 for _ in range(16)]
    for al in range(16):
        for k4 in range(256):
            bpr, kdiv = T.bpr_of(k4), T.kdiv_of(k4)
            V[al][k4] = V16[al][bpr] if not T.dot_parity(al, kdiv) else -V16[al][bpr]
    flat = [V[i//256][i%256] for i in range(4096)]
    Vg = [[np.exp(2j*np.pi*(int(Ew[i*256+j])%8)/8) * flat[int(Pw[i*256+j])] for j in range(256)] for i in range(16)]
    a = [Vg[al][0] for al in range(16)]
    D = [sum(a[e]*a[al ^ e] for e in range(16)) for al in range(16)]
    k4b = [T.k4_of(bp, 0) for bp in range(16)]
    out = []; z0list = []
    for al in range(16):
        for bp in range(16):
            if T.parity(al, bp) == 0:
                Mv = sum(Vg[al ^ e][k4b[bp]]*Vg[e][k4b[bp]] for e in range(16))
                out.append(abs(Mv)/np.sqrt(abs(D[al])/abs(D[0])))
    v = np.array(out); return np.sort(v/v.max())
# need V16 over C: theta constants at tau of curve 1 (normalized)
TH = theta_all(tau, 14); V16 = [[TH[(al, be)]/TH[(0, 0)] if (bin(al & be).count('1') % 2 == 0) else 0 for be in range(16)] for al in range(16)]
for word in ("Dshear01 T_22 S T_03 T_22",):
    pm = pipeline_mags(word)
    G = gamma_of(word.split(" ")); Gt = G.T
    KR = [np.concatenate([Gt[:4, i], Gt[4:, i]]) for i in range(4)]
    tp2, Gm = quotient_period(KR)
    thq = theta_all(tp2, 12)
    mq = np.sort(np.array([abs(x) for x in thq.values()])); mq = mq/mq.max()
    nz = mq[mq > 1e-9]; pm = pm[len(pm)-len(nz):] if len(pm) >= len(nz) else pm
    mq = nz
    print("pipeline vs explicit quotient magnitudes (triple word): max diff %.2e" % np.abs(pm - mq).max())
