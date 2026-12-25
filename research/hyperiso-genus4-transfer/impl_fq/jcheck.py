import json, itertools as it, numpy as np, sys
sys.path.insert(0, "core"); import theta_maps as T, schottky as SCH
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
def J_of(V):
    pis = []
    for cs in SCH.COSETS:
        p = 1.0+0j
        for (al, bp) in cs: p *= V.get((al, bp), 0.0)
        pis.append(p)
    p1, p2, p3 = pis
    return p1*p1+p2*p2+p3*p3-2*(p1*p2+p1*p3+p2*p3), pis
d = json.load(open("../impl_m3/g4_data.json"))
tau = np.array([[complex(s.replace(" ", "").replace("+-", "-")) for s in row] for row in d["omega"]])
for name, tp in (("curve1 tau", tau),):
    th = theta_all(tp, 14); mx = max(abs(x) for x in th.values()); V = {k: v/mx for k, v in th.items()}
    J, pis = J_of(V); print(name, "J/(max^32) = %.2e" % (abs(J)/mx**32) if False else "", "J = %.2e" % abs(J))
# random generic period matrix (Siegel upper half space)
rng = np.random.default_rng(2)
A = rng.normal(size=(4,4)); Im = A @ A.T + 4*np.eye(4); Re = rng.normal(size=(4,4))*0.3; Re = (Re+Re.T)/2
tp = Re + 1j*Im
th = theta_all(tp, 8); mx = max(abs(x) for x in th.values()); V = {k: v/mx for k, v in th.items()}
J, pis = J_of(V); print("random tau: J = %.2e" % abs(J), " (max theta %.2e)" % mx)
