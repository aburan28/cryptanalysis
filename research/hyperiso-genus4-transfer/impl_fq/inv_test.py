# Stream 1: structure-change invariance of the Schottky test over C.
# Apply the implemented level-4 structure changes (generators S, T_B, D_L) to (a) the start (a Jacobian)
# and (b) the step-1 state (a non-Jacobian); J = 0 must be preserved by structure changes.
import json, itertools as it, numpy as np, sys, pickle
sys.path.insert(0, "core"); import theta_maps as T, schottky as SCH
src = open("verify_kernel.py").read(); exec(src[:src.index("def theta_consts")])
def theta_all(tp, N):
    grid = np.array(list(it.product(range(-N, N + 1), repeat=4)), float)
    Q = np.einsum('ni,ij,nj->n', grid, tp, grid); out = {}
    for al in range(16):
        av = np.array([(al >> i) & 1 for i in range(4)], float) / 2
        q = Q + 2 * (grid @ (tp @ av)) + av @ (tp @ av)
        for be in range(16):
            if bin(al & be).count('1') % 2: continue
            bv = np.array([(be >> i) & 1 for i in range(4)], float) / 2
            out[(al, be)] = np.sum(np.exp(1j * np.pi * q) * np.exp(2j * np.pi * (grid @ bv + av @ bv)))
    return out
def Jratio(V):
    pis = []
    for cs in SCH.COSETS:
        p = 1.0 + 0j
        for (al, be) in cs: p *= V[al][be]
        pis.append(p)
    p1, p2, p3 = pis; J = p1*p1 + p2*p2 + p3*p3 - 2*(p1*p2 + p1*p3 + p2*p3)
    sc = max(abs(p) for p in pis) ** 2
    return abs(J) / sc
def lift(V16):
    V = [[None]*256 for _ in range(16)]
    for al in range(16):
        for k4 in range(256):
            bpr, kdiv = T.bpr_of(k4), T.kdiv_of(k4)
            V[al][k4] = V16[al][bpr] if not T.dot_parity(al, kdiv) else -V16[al][bpr]
    return V
def project(V): return [[V[al][T.k4_of(bpr, 0)] for bpr in range(16)] for al in range(16)]
def apply_change(V16, Pw, Ew):
    V = lift(V16); flat = [V[i//256][i%256] for i in range(4096)]
    Vg = [[np.exp(2j*np.pi*(int(Ew[i*256+j]) % 8)/8) * flat[int(Pw[i*256+j])] for j in range(256)] for i in range(16)]
    return project(Vg)
d = json.load(open("../impl_m3/g4_data.json"))
tau = np.array([[complex(s.replace(" ", "").replace("+-", "-")) for s in row] for row in d["omega"]])
TH = theta_all(tau, 14); V16 = [[TH[(al, be)]/TH[(0, 0)] if bin(al & be).count('1') % 2 == 0 else 0 for be in range(16)] for al in range(16)]
print("start (Jacobian): J ratio %.2e" % Jratio(V16), flush=True)
WORDS = pickle.load(open("lagrangian_words_py.pkl", "rb"))
byword = {tuple(w): (P, E) for (w, P, E) in WORDS.values()}
gens = [w for w in byword if len(w) == 1]
print("generators:", [" ".join(g) for g in gens], flush=True)
for g in gens:
    Pw, Ew = byword[g]
    Vg = apply_change(V16, Pw, Ew)
    print("  start + %-10s : J ratio %.2e" % (" ".join(g), Jratio(Vg)), flush=True)
# step-1 state (non-Jacobian)
w1 = "T_22 T_33 T_02 Dshear03 T_13"
def step_c(V16, word, Pw, Ew, eps):
    V = lift(V16); flat = [V[i//256][i%256] for i in range(4096)]
    Vg = [[np.exp(2j*np.pi*(int(Ew[i*256+j]) % 8)/8) * flat[int(Pw[i*256+j])] for j in range(256)] for i in range(16)]
    a = [Vg[al][0] for al in range(16)]
    D = [sum(a[e]*a[al ^ e] for e in range(16)) for al in range(16)]
    rts = [np.sqrt(D[al]/D[0]) for al in range(16)]
    k4b = [T.k4_of(bp, 0) for bp in range(16)]
    M = [[sum(Vg[al ^ e][k4b[bp]]*Vg[e][k4b[bp]] for e in range(16)) for bp in range(16)] for al in range(16)]
    Vp = [[0j]*16 for _ in range(16)]
    for al in range(16):
        bal = rts[al] if al == 0 or eps[al-1] == 1 else -rts[al]
        for bp in range(16):
            if T.parity(al, bp) == 0: Vp[al][bp] = M[al][bp]/bal
    return Vp
Pw, Ew = byword[tuple(w1.split(" "))]
eps1 = pickle.load(open("walk_eps.pkl", "rb"))[0][0]
V1 = step_c(V16, w1, Pw, Ew, eps1)
print("step-1 state (non-Jacobian): J ratio %.2e" % Jratio(V1), flush=True)
for g in gens:
    Pg, Eg = byword[tuple(g)]
    Vg = apply_change(V1, Pg, Eg)
    print("  step1 + %-10s : J ratio %.2e" % (" ".join(g), Jratio(Vg)), flush=True)
