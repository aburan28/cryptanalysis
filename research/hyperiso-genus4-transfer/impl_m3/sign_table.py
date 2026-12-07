# Compute the sign table (partition S4 -> sign) for both curves and compare.
import numpy as np, itertools as it, json
def table(jsonfile):
    d = json.load(open(jsonfile))
    tau = np.array([[complex(s.replace(" ","").replace("+-","-")) for s in row] for row in d["omega"]])
    a = d["a"]
    def theta(c, N=12):
        av = np.array([(c[0]>>i)&1 for i in range(4)], dtype=float)/2.0
        bv = np.array([(c[1]>>i)&1 for i in range(4)], dtype=float)/2.0
        grid = np.array(list(it.product(range(-N,N+1), repeat=4)), dtype=float)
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
    for S4 in it.combinations(range(9), 4):
        T = [k for k in range(9) if k not in S4]
        W[S4] = (abs(Vs([a[i] for i in S4]) * Vs([a[i] for i in T])), S4, T)
    c_est = np.median(list(r4.values()))/np.median([w[0] for w in W.values()])
    used, out = set(), {}
    for _, S4, T in sorted(W.values(), key=lambda w: -w[0]):
        bc = min((c for c in r4 if c not in used), key=lambda c: abs(r4[c]-c_est*W[S4][0])/(c_est*W[S4][0]))
        used.add(bc)
        sv = Vs([a[i] for i in S4]) * Vs([a[i] for i in T])
        out[S4] = (bc, 1 if np.real(th[bc]**4/sv) > 0 else -1)
    return out
t1 = table("g4_data.json")
t2 = table("g4b_data.json")
same_char = sum(1 for S in t1 if t1[S][0] == t2[S][0])
same_sign = sum(1 for S in t1 if t1[S][1] == t2[S][1])
print("partitions where the paired CHARACTERISTIC agrees between the two curves: %d/126" % same_char)
print("partitions where the SIGN agrees: %d/126" % same_sign)
json.dump({str(list(S)): [list(t1[S][0]), t1[S][1], list(t2[S][0]), t2[S][1]] for S in t1},
          open("sign_tables.json","w"), indent=0)
print("saved sign_tables.json")
