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
def diag(tp, N, label):
    th = theta_all(tp, N); mx = max(abs(x) for x in th.values())
    V = {k: v/mx for k, v in th.items()}
    V16 = [[V.get((al, be), 0) for be in range(16)] for al in range(16)]
    J, p1, p2, p3 = SCH.J_of(V16)
    pis = [p1, p2, p3]; sc = max(abs(p) for p in pis) ** 2
    nz = sum(1 for al in range(16) for be in range(16) if T.parity(al, be) == 0 and V16[al][be] != 0)
    print("%-24s |J|/max|pi|^2 = %.2e ; |J| = %.2e ; nz = %d ; pi's = %s" % (label, abs(J)/sc, abs(J), nz, ["%.2e" % abs(p) for p in pis]))
d = json.load(open("../impl_m3/g4_data.json"))
tau = np.array([[complex(s.replace(" ", "").replace("+-", "-")) for s in row] for row in d["omega"]])
diag(tau, 14, "curve1 (Jacobian)")
rng = np.random.default_rng(2)
A = rng.normal(size=(4,4)); Im = A @ A.T + 4*np.eye(4); Re = rng.normal(size=(4,4))*0.3; Re = (Re+Re.T)/2
diag(Re + 1j*Im, 8, "generic tau")
# decomposable: E x B3 (B3 from a genus-3 hyperelliptic curve period matrix? use a random H_3 tau)
d3 = json.load(open("../impl_m3/g4_data.json"))
tau3 = np.array([[complex(s.replace(" ", "").replace("+-", "-")) for s in row] for row in d3["omega"]])[:3,:3]   # not a valid H3 tau, just for a block test
tE = 1j*0.9
tp_prod = np.zeros((4,4), complex); tp_prod[0,0] = tE; tp_prod[1:,1:] = tau3*1.0
diag(tp_prod, 8, "block tau (control)")
src = open("verify_kernel.py").read(); exec(src[src.index("d = json.load"):src.index("def theta_consts")])
w = "Dshear01 T_22 S T_03 T_22"; G = gamma_of(w.split(" ")); Gt = G.T
KR = [np.concatenate([Gt[:4, i], Gt[4:, i]]) for i in range(4)]
tp, Gm = quotient_period(KR)
diag(tp, 12, "triple quotient")
