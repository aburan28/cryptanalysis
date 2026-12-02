import json, itertools as it, numpy as np, sys, pickle
sys.path.insert(0, "core"); import theta_maps as T, schottky as SCH
src = open("verify_kernel.py").read(); exec(src[:src.index("def theta_consts")])   # tau, GM, gamma_of
WORDS = pickle.load(open("lagrangian_words_py.pkl", "rb")); by_word = {" ".join(w): key for key, (w, P, E) in WORDS.items()}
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
def diag(tp, N, label):
    th = theta_all(tp, N); mx = max(abs(x) for x in th.values())
    V = [[th[(al, be)]/mx if (bin(al & be).count('1') % 2 == 0) else 0 for be in range(16)] for al in range(16)]
    pis = []
    for cs in SCH.COSETS:
        p = 1.0+0j
        for (al, be) in cs: p *= V[al][be]
        pis.append(p)
    p1, p2, p3 = pis; J = p1*p1+p2*p2+p3*p3-2*(p1*p2+p1*p3+p2*p3)
    sc = max(abs(p) for p in pis)**2
    nz = sum(1 for al in range(16) for be in range(16) if T.parity(al, be) == 0 and abs(V[al][be]) > 1e-9)
    print("%-28s |J|/max|pi|^2 = %.3e ; nz = %d ; min Im eig %.4f" % (label, abs(J)/sc, nz, np.linalg.eigvalsh(tp.imag)[0]), flush=True)
words = ["T_22 T_33 T_02 Dshear03 T_13", "T_00 T_22 T_33 T_12 T_13 S"]
diag(tau, 14, "start")
t = tau
for i, w in enumerate(words):
    G = gamma_of(w.split(" "))
    t = act(G, t) / 2
    diag(t, 18 if i == 1 else 14, "step %d (gamma%d..gamma1 tau/%d)" % (i+1, i+1, 2**(i+1)))
