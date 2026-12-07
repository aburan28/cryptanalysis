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
d = json.load(open("Hprime_data.json"))
tp = np.array([[complex(s.replace(" ", "").replace("+-", "-")) for s in row] for row in d["omega"]])
th = theta_all(tp, 16); mx = max(abs(x) for x in th.values())
V = [[th[(al, be)]/mx if bin(al & be).count('1') % 2 == 0 else 0 for be in range(16)] for al in range(16)]
pis = []
for cs in SCH.COSETS:
    p = 1.0 + 0j
    for (al, be) in cs: p *= V[al][be]
    pis.append(p)
p1, p2, p3 = pis; J = p1*p1 + p2*p2 + p3*p3 - 2*(p1*p2 + p1*p3 + p2*p3)
sc = max(abs(p) for p in pis) ** 2
nz = sum(1 for al in range(16) for be in range(16) if T.parity(al, be) == 0 and abs(V[al][be]) > 1e-9)
print("H' (genuine Jacobian): J ratio %.2e ; nz %d ; first ratios:" % (abs(J)/sc, nz), np.round([V[al][be]**4 for al in range(2) for be in range(4)], 3))
