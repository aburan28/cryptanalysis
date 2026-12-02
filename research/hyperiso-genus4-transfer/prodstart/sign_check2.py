"""sign_check2.py -- sign character of the Thomae fourth powers for several curves.

Usage: python3 sign_check2.py g4b [g4c ...]
Reads impl_m3/<curve>_data.json + impl_m3/transport_pairs_<suffix>.json, recomputes the theta
constants from the period matrix, matches them to |W_S|, and reports
  * the number of negative signs relative to one common constant,
  * whether the sign function is the character (-1)^{<c,v>} (and which v),
  * whether the z exponents of the transport file give the same character.
"""
import json, itertools, sys
import numpy as np

HERE = "/Volumes/SSD990/llm/tmp/opencode/hyperiso"
name = sys.argv[1]
suffix = "" if name == "g4" else "_" + name[2:]
d = json.load(open(HERE + "/impl_m3/%s_data.json" % name))
tau = np.array([[complex(s.replace(" ", "").replace("+-", "-")) for s in row] for row in d["omega"]])
a = d["a"]


def thetas(N=8):
    even = [(p, q) for p in range(16) for q in range(16) if bin(p & q).count('1') % 2 == 0]
    grid = np.array(list(itertools.product(range(-N, N + 1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    av = np.array([[((c[0] >> i) & 1) / 2 for i in range(4)] for c in even])
    bv = np.array([[((c[1] >> i) & 1) / 2 for i in range(4)] for c in even])
    WV = av @ tau
    C0 = np.einsum('ni,ni->n', WV, av)
    lin = grid @ WV.T
    ph = grid @ bv.T + np.einsum('ni,ni->n', av, bv)[None, :]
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

even, th = thetas()
mags = np.abs(th)
med = np.median(mags)
thd = {c: th[i] for i, c in enumerate(even)}
non = [c for c in even if abs(thd[c]) > 1e-10 * med]
print("%s: a = %s ; nonzero %d" % (name, a, len(non)))
cest = np.median([abs(thd[c]) ** 4 for c in non]) / np.median([abs(w) for w in W.values()])
pairs = []
used = set()
for c in sorted(non, key=lambda c: -abs(thd[c])):
    best = min((S for S in W if S not in used), key=lambda S: abs(abs(thd[c]) ** 4 - cest * abs(W[S])))
    used.add(best)
    pairs.append((c, best, thd[c]))
c0 = pairs[0][2] ** 4 / W[pairs[0][1]]
cs = np.array([v ** 4 / W[S] for (c, S, v) in pairs])
print("  theta^4/W relative spread %.2e" % (np.abs(cs - c0).max() / abs(c0)))
sc = {}
for (c, S, val) in pairs:
    r = (val ** 4) / (c0 * W[S])
    s = 1 if abs(r - 1) < 1e-6 else (-1 if abs(r + 1) < 1e-6 else 0)
    assert s != 0, (c, S, r)
    sc[c[0] | (c[1] << 4)] = s
neg = sum(1 for x in sc.values() if x == -1)
vs = [v for v in range(256) if all(((-1) ** (bin(k & v).count('1') % 2)) == s for k, s in sc.items())]
print("  SIGNS: %d negative of %d ; sign character v = %s" % (neg, len(sc), vs))
# compare with the transport z exponents
try:
    tr = json.load(open(HERE + "/impl_m3/" + ("transport_pairs.json" if name == "g4" else "transport_pairs_%s.json" % name[2:])))
    sfq = {(c[0] | (c[1] << 4)): (-1) ** (int(z) % 2) for (c, S, z) in tr["pairs"]}
    vsq = [v for v in range(256) if all(((-1) ** (bin(k & v).count('1') % 2)) == s for k, s in sfq.items())]
    agree = all(sfq.get(k) == s for k, s in sc.items())
    print("  transport z signs: %d negative ; character v = %s ; agree with C recomputation: %s"
          % (sum(1 for x in sfq.values() if x == -1), vsq, agree))
except FileNotFoundError:
    print("  (no transport file)")
