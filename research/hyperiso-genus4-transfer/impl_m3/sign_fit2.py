# Exact pairing (integer products) + quadratic-form fit of the signs in the CHARACTERISTIC bits.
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
nzchars = [c for c in even_chars if abs(th[c])**8 > 1e-50*mx]
r4 = {c: abs(th[c])**4 for c in nzchars}
def Vs(S):
    r = 1
    for i in range(len(S)):
        for j in range(i+1, len(S)): r *= (S[i]-S[j])
    return r
Ws = {}
for S4 in itertools.combinations(range(9), 4):
    T = [k for k in range(9) if k not in S4]
    Ws[S4] = abs(Vs([a[i] for i in S4]) * Vs([a[i] for i in T]))
vals = sorted(Ws.values())
gaps = [vals[i+1]/vals[i] for i in range(125)]
print("min ratio between consecutive distinct products: %.4f (must be >> 1+1e-8 for exact pairing)" % min(gaps))
dup = len(vals) - len(set(vals))
print("duplicate products:", dup)
c_est = np.median([r4[c] for c in nzchars]) / np.median(list(Ws.values()))
pairs = []
used = set()
for S4, W in sorted(Ws.items(), key=lambda kv: -kv[1]):
    best, bc = None, None
    for c in nzchars:
        if c in used: continue
        if best is None or abs(r4[c] - c_est*W)/ (c_est*W) < best:
            best, bc = abs(r4[c]-c_est*W)/(c_est*W), c
    if best < 1e-6:
        pairs.append((S4, bc)); used.add(bc)
    else:
        print("UNMATCHED partition!", S4, best)
print("exactly paired: %d/126" % len(pairs))
# signs with signed Vandermondes
data = []
for S4, c in pairs:
    T = [k for k in range(9) if k not in S4]
    sv = Vs([a[i] for i in S4]) * Vs([a[i] for i in T])
    r = th[c]**4 / sv
    b = 1 if np.real(r) > 0 else 0
    # feature vector: characteristic bits (m', m'') = 8 bits, quadratic (28+8 = 36 features + const)
    mb = np.array([(c[0]>>i)&1 for i in range(4)] + [(c[1]>>i)&1 for i in range(4)], dtype=np.int8)
    data.append((mb, b))
def features(mb):
    return np.array([mb[i]*mb[j] for i in range(8) for j in range(i, 8)], dtype=np.int8)
F = np.array([features(mb) for mb, b in data], dtype=np.int8)
B = np.array([b for mb, b in data], dtype=np.int8)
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
rng = np.random.default_rng(7)
idx = rng.permutation(len(data)); train, test = idx[:80], idx[80:]
sol = solve_f2(F[train], B[train])
print("signs = quadratic form in characteristic bits: consistent on 80:", sol is not None)
if sol is not None:
    pred = (F[test] @ sol) % 2
    print("  cross-validation on %d held-out: accuracy %.3f" % (len(test), (pred == B[test]).mean()))
    print("  full fit consistent:", solve_f2(F, B) is not None)
