# Test classical sign candidates: is theta^4 / candidate  a COMMON complex constant
# (magnitude AND phase) across all 126 partitions?
import numpy as np, itertools, json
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
c_est = np.median(list(r4.values()))/np.median([w[0] for w in W.values()])
pairs = []
used = set()
for _, S4, T in sorted(W.values(), key=lambda w: -w[0]):
    bc = min((c for c in r4 if c not in used), key=lambda c: abs(r4[c]-c_est*W[S4][0])/(c_est*W[S4][0]))
    pairs.append((S4, T, bc)); used.add(bc)
def inv(S4, T):
    return sum(1 for i in S4 for j in T if i > j) % 2
def cut(S4, T):
    r = 1
    for i in S4:
        for j in T: r *= (a[i]-a[j])
    return r
cands = {
 "C1: V+(S)V+(T)":            lambda S4, T: Vs([a[i] for i in S4]) * Vs([a[i] for i in T]),
 "C2: (-1)^inv V V":          lambda S4, T: (-1)**inv(S4,T) * Vs([a[i] for i in S4]) * Vs([a[i] for i in T]),
 "C3: 1/D(S) cut product":    lambda S4, T: 1/cut(S4, T),
 "C4: (-1)^inv / D(S)":       lambda S4, T: (-1)**inv(S4,T) / cut(S4, T),
 "C5: V+V+ x sign(D)":        lambda S4, T: (1 if cut(S4,T)>0 else -1) * Vs([a[i] for i in S4]) * Vs([a[i] for i in T]),
}
for name, f in cands.items():
    rats = np.array([th[c]**4 / f(S4, T) for S4, T, c in pairs])
    ok_mag = (np.abs(rats).max()-np.abs(rats).min())/np.abs(rats).mean()
    ok_ph = np.abs(np.angle(rats/rats[0])).max()
    print("%-24s mag spread %.2e ; phase spread %.3e rad  -> %s" % (
        name, ok_mag, ok_ph, "CONSTANT (sign rule found!)" if ok_mag < 1e-6 and ok_ph < 1e-6 else "no"))
