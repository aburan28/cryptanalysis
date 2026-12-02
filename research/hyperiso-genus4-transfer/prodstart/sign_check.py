"""sign_check.py -- independent check (numpy, double precision, convergence-tested) of the
Thomae FOURTH-POWER SIGNS for curve 1.

For each of the 126 nonvanishing even characteristics c we compute theta_c from the period matrix
in impl_m3/g4_data.json, match |theta_c|^4 to the exact integer |W_S|, and record
    s_c = sign( theta_c^4 / (C * W_S) ),   C = one common complex constant.
Then we test whether s is a linear character or a quadratic form in c.
"""
import json, itertools, sys
import numpy as np

HERE = "/Volumes/SSD990/llm/tmp/opencode/hyperiso"
d = json.load(open(HERE + "/impl_m3/g4_data.json"))
tau = np.array([[complex(s.replace(" ", "").replace("+-", "-")) for s in row] for row in d["omega"]])
a = d["a"]


def thetas(N):
    even = [(p, q) for p in range(16) for q in range(16) if bin(p & q).count('1') % 2 == 0]
    grid = np.array(list(itertools.product(range(-N, N + 1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    av = np.array([[((c[0] >> i) & 1) / 2 for i in range(4)] for c in even])       # (136,4)
    bv = np.array([[((c[1] >> i) & 1) / 2 for i in range(4)] for c in even])
    WV = av @ tau                                                                # (136,4)
    C0 = np.einsum('ni,ni->n', WV, av)                                           # (136,)
    lin = grid @ WV.T                                                            # (G,136)
    ph = grid @ bv.T + np.einsum('ni,ni->n', av, bv)[None, :]                    # (G,136)
    E = np.exp(1j * np.pi * (Q[:, None] + 2 * lin + C0[None, :])) * np.exp(2j * np.pi * ph)
    return even, E.sum(axis=0)


def Vs(S):
    r = 1
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            r *= (S[i] - S[j])
    return r


W = {}
for S4 in itertools.combinations(range(9), 4):
    T = [k for k in range(9) if k not in S4]
    W[tuple(S4)] = int(Vs([a[i] for i in S4]) * Vs([a[i] for i in T]))

for N in (6, 8, 10):
    even, th = thetas(N)
    mags = np.abs(th)
    med = np.median(mags)
    nz = mags > 1e-10 * med
    print("N=%d: nonzero %d, vanishing %d" % (N, int(nz.sum()), int((~nz).sum())))
    if N == 10:
        break

# ---- pairing by magnitudes
even = [c for c in even]
thd = {c: th[i] for i, c in enumerate(even)}
non = [c for c in even if abs(thd[c]) > 1e-10 * med]
cest = np.median([abs(thd[c]) ** 4 for c in non]) / np.median([abs(w) for w in W.values()])
pairs = []
used = set()
for c in sorted(non, key=lambda c: -abs(thd[c])):
    best = min((S for S in W if S not in used), key=lambda S: abs(abs(thd[c]) ** 4 - cest * abs(W[S])))
    used.add(best)
    pairs.append((c, best, thd[c]))
print("paired %d characteristics" % len(pairs))
cs = np.array([v ** 4 / W[S] for (c, S, v) in pairs])
c0 = cs[0]
print("theta^4/W : relative spread %.2e" % (np.abs(cs - c0).max() / abs(c0)))
sgn = {}
neg = 0
for (c, S, v) in pairs:
    r = (v ** 4) / (c0 * W[S])
    s = 1 if abs(r - 1) < 1e-6 else (-1 if abs(r + 1) < 1e-6 else 0)
    assert s != 0, (c, S, r)
    sgn[c] = s
    neg += (s == -1)
print("SIGNS: %d negative of %d" % (neg, len(pairs)))

# ---- is s a linear character / quadratic form in the 8-bit characteristic?
def code(c):
    return c[0] | (c[1] << 4)
sc = {code(c): sgn[c] for c in sgn}
lin = [v for v in range(256) if all(((-1) ** (bin(k & v).count('1') % 2)) == s for k, s in sc.items())]
print("linear-character patterns matching: %d" % len(lin))
pts = list(sc.keys())
b = {}
for x in pts:
    for y in pts:
        z = x ^ y
        if z in sc:
            b[(x, y)] = 0 if sc[x] * sc[y] * sc[z] == 1 else 1
viol = tested = 0
for x in pts:
    for y in pts:
        for y2 in pts:
            if (x, y) in b and (x, y2) in b and (x, y ^ y2) in b:
                tested += 1
                viol += (b[(x, y)] ^ b[(x, y2)] ^ b[(x, y ^ y2)])
print("quadratic-form bilinearity: %d violations of %d tests" % (viol, tested))
