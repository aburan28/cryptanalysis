# Stream 3: independent complex Schottky test of ACTUAL census hits.
# For a word from the corrected census (rev table), the state is the theta constants at tau_w = (gamma_w tau)/2.
# Compute J ratio there by direct series (no pipeline, no anchors).  A genuine Jacobian would give ~1e-20;
# accidental zeros give O(1).
import json, itertools as it, numpy as np, sys, pickle
sys.path.insert(0, "core"); import theta_maps as T, schottky as SCH
src = open("verify_kernel.py").read(); exec(src[:src.index("def theta_consts")])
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
def jr(tp, N, label):
    th = theta_all(tp, N); mx = max(abs(x) for x in th.values())
    V = [[th[(al, be)]/mx if bin(al & be).count('1') % 2 == 0 else 0 for be in range(16)] for al in range(16)]
    pis = []
    for cs in SCH.COSETS:
        p = 1.0 + 0j
        for (al, be) in cs: p *= V[al][be]
        pis.append(p)
    p1, p2, p3 = pis; J = p1*p1 + p2*p2 + p3*p3 - 2*(p1*p2 + p1*p3 + p2*p3)
    sc = max(abs(p) for p in pis) ** 2
    nz = sum(1 for al in range(16) for be in range(16) if T.parity(al, be) == 0 and abs(V[al][be]) > 1e-9)
    print("%-46s q=%d: J ratio %.2e ; nz %d" % (label, P, abs(J)/sc, nz), flush=True)
REV = pickle.load(open("lagrangian_words_rev.pkl", "rb")); byword = {" ".join(w): (P, E) for (w, P, E) in REV.values()}
# pick actual census J0 words (from the corrected census files) and a non-hit control
CASES = [
    ("c1", "T_03 T_00", 59), ("c1", "T_02 T_22", 59),
    ("c3", "S T_13", 59), ("c3", "T_13 T_33 T_22", 59),
    ("c1", "Dshear01 T_22 S T_03 T_22", 19),   # the triple hit
    ("c1", "", 59),                              # identity word (control: non-hit)
]
DATA = {"c1": "../impl_m3/g4_data.json", "c2": "../impl_m3/g4b_data.json", "c3": "../impl_m3/g4c_data.json", "c4": "../impl_m3/g4d_data.json"}
for c, word, P in CASES:
    d = json.load(open(DATA[c]))
    tau = np.array([[complex(s.replace(" ", "").replace("+-", "-")) for s in row] for row in d["omega"]])
    if word == "":
        jr(tau, 14, "c1 identity (control)")
        continue
    G = gamma_of(word.split(" "))
    tp = act(G, tau) / 2
    jr(tp, 16, "%s '%s'" % (c, word))
