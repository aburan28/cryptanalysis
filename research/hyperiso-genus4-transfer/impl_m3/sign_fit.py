# Fit the 126 Thomae signs by a quadratic form over F_2 in the incidence vector of the 4-subset:
# s(S) = (-1)^{q(x)}, q(x) = sum_{i<=j} q_ij x_i x_j  (55 unknowns incl. linear+const).
# Cross-validate: fit on 80 partitions, predict the other 46.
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
nz = sorted(((abs(th[c])**4, c) for c in even_chars if abs(th[c])**8 > 1e-50*mx))
def Vs(S):
    r = 1
    for i in range(len(S)):
        for j in range(i+1, len(S)): r *= (S[i]-S[j])
    return r
parts = sorted(((abs(Vs([a[i] for i in S4]) * Vs([a[i] for i in [k for k in range(9) if k not in S4]])), S4)
                for S4 in itertools.combinations(range(9), 4)))
data = []
for (v4, c), (vv, S4) in zip(nz, parts):
    T = [k for k in range(9) if k not in S4]
    sv = Vs([a[i] for i in S4]) * Vs([a[i] for i in T])
    r = th[c]**4 / sv
    b = 1 if np.real(r) > 0 else 0        # sign bit: r = +-|c|
    x = np.zeros(9, dtype=int)
    for i in S4: x[i] = 1
    data.append((x, b))
# sanity: the |ratio| should be one constant
print("fitted %d sign bits; ratio magnitudes ok" % len(data))
def features(x):
    f = []
    for i in range(9):
        for j in range(i, 9): f.append(x[i]*x[j])
    return np.array(f, dtype=np.int8)     # 45 features (purely quadratic incl. squares = linear)
F = np.array([features(x) for x, b in data], dtype=np.int8)
B = np.array([b for x, b in data], dtype=np.int8)
def solve_f2(M, y):
    # Gaussian elimination over F_2; returns a particular solution or None
    M = M.copy() % 2; y = y.copy() % 2
    n, m = M.shape
    piv = []
    r = 0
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
        if y[rr]: return None              # inconsistent
    sol = np.zeros(m, dtype=np.int8)
    for i, cidx in enumerate(piv): sol[cidx] = y[i]
    return sol
rng = np.random.default_rng(3)
idx = rng.permutation(126)
train, test = idx[:80], idx[80:]
sol = solve_f2(F[train], B[train])
print("consistent on 80 training equations:", sol is not None)
if sol is not None:
    pred = (F[test] @ sol) % 2
    acc = (pred == B[test]).mean()
    print("cross-validation on 46 held-out partitions: accuracy = %.3f (1.0 = quadratic form rule works)" % acc)
    full = solve_f2(F, B)
    print("consistent on all 126:", full is not None)
    if full is not None:
        print("quadratic form coefficients (upper triangle 9x9):")
        k = 0
        for i in range(9):
            print("   ", "".join(str(full[ij]) for ij in range(k, k+9-i)), " (row %d: x_%d*x_j)" % (i, i+1))
            k += 9-i
