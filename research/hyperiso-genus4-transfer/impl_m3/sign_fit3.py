# Resolve the 2 duplicate-product pairings by trying both assignments; fit quadratic form in
# characteristic bits over F_2 on ALL 126 with the right assignment.
import numpy as np, itertools, json
from collections import Counter
d = json.load(open("g4_data.json"))
tau = np.array([[complex(s.replace(" ","").replace("+-","-")) for s in row] for row in d["omega"]])
a = d["a"]
def theta(c, N=12):
    av = np.array([(c[0]>>i)&1 for i in range(4)], dtype=float)/2.0
    bv = np.array([(c[1]>>i)&1 for i in range(4)], dtype=float)/2.0
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    w = tau @ av; c0 = av @ (tau @ av)
    q = Q + 2.0*(grid @ w) + c0
    return np.sum(np.exp(2j*np.pi*(grid @ bv + av @ bv)) * np.exp(1j*np.pi*q))
even_chars = [(mp,mpp) for mp in range(16) for mpp in range(16) if bin(mp&mpp).count('1')%2==0]
th = {c: theta(c) for c in even_chars}
mx = max(abs(th[c])**8 for c in even_chars)
r4 = {c: abs(th[c])**4 for c in even_chars if abs(th[c])**8 > 1e-50*mx}
def Vs(S):
    r = 1
    for i in range(len(S)):
        for j in range(i+1, len(S)): r *= (S[i]-S[j])
    return r
W = {}
for S4 in itertools.combinations(range(9), 4):
    T = [k for k in range(9) if k not in S4]
    W[S4] = (abs(Vs([a[i] for i in S4]) * Vs([a[i] for i in T])), S4, T)
cnt = Counter(w[0] for w in W.values())
dups = [v for v, n in cnt.items() if n > 1]
print("duplicate product values:", dups)
dupS = [S4 for S4, w in W.items() if w[0] in dups]
print("partitions with duplicate products:", dupS)
c_est = np.median(list(r4.values()))/np.median([w[0] for w in W.values()])
# base pairing (greedy, ties broken arbitrarily) + record the ambiguous groups
amb = []
for dv in dups:
    grp_S = [S4 for S4 in W if W[S4][0] == dv]
    # the two theta values closest to c_est*dv
    grp_c = sorted((c for c in r4), key=lambda c: abs(r4[c]-c_est*dv))[:2]
    amb.append((grp_S, grp_c))
base = []
used = set()
for _, S4, T in sorted(W.values(), key=lambda w: -w[0]):
    bc = min((c for c in r4 if c not in used), key=lambda c: abs(r4[c]-c_est*W[S4][0])/(c_est*W[S4][0]))
    base.append([S4, T, bc]); used.add(bc)
def signbit(S4, T, c):
    sv = Vs([a[i] for i in S4]) * Vs([a[i] for i in T])
    return 1 if np.real(th[c]**4/sv) > 0 else 0
def feats(c):
    mb = np.array([(c[0]>>i)&1 for i in range(4)] + [(c[1]>>i)&1 for i in range(4)], dtype=np.int8)
    return np.array([mb[i]*mb[j] for i in range(8) for j in range(i, 8)], dtype=np.int8)
def solve_f2(M, y):
    M = M.copy() % 2; y = y.copy() % 2
    n, m = M.shape; piv = []; r = 0
    for cidx in range(m):
        pr = None
        for rr in range(r, n):
            if M[rr, cidx]: pr = rr; break
        if pr is None: continue
        M[[r, pr]] = M[[pr, r]]; y[[r, pr]] = y[[pr, r]]
        for rr in range(n):
            if rr != r and M[rr, cidx]:
                M[rr] ^= M[r]; y[rr] ^= y[r]
        piv.append(cidx); r += 1
        if r == n: break
    for rr in range(r, n):
        if y[rr]: return None
    sol = np.zeros(m, dtype=np.int8)
    for i, cidx in enumerate(piv): sol[cidx] = y[i]
    return sol
# swap the ambiguous pairings in all 2^len(amb) ways (only pairs within each duplicate group)
import itertools as it
for combo in it.product([0,1], repeat=len(amb)):
    rows = [tuple(r) for r in base]
    for (grp_S, grp_c), sw in zip(amb, combo):
        i1 = next(i for i, r in enumerate(rows) if r[0] == grp_S[0])
        i2 = next(i for i, r in enumerate(rows) if r[0] == grp_S[1])
        c1, c2 = rows[i1][2], rows[i2][2]
        if sw:
            rows[i1] = (rows[i1][0], rows[i1][1], c2)
            rows[i2] = (rows[i2][0], rows[i2][1], c1)
    F = np.array([feats(c) for _, _, c in rows], dtype=np.int8)
    B = np.array([signbit(S4, T, c) for S4, T, c in rows], dtype=np.int8)
    sol = solve_f2(F, B)
    print("swap combo %s: consistent on all 126: %s" % (combo, sol is not None))
    if sol is not None:
        np.save("sign_q.npy", sol)
        print("   -> QUADRATIC FORM FOUND; coefficients saved")
        break
