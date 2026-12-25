from fractions import Fraction
import numpy as np, itertools, json
d = json.load(open("g4_data.json"))
tau = np.array([[complex(s.replace(" ","").replace("+-","-")) for s in row] for row in d["omega"]])
P = {int(k): Fraction(v) for k, v in d["P"].items()}
def theta(c, tau, N=12):
    a = np.array([(c[0]>>i)&1 for i in range(4)], dtype=float)/2.0
    b = np.array([(c[1]>>i)&1 for i in range(4)], dtype=float)/2.0
    grid = np.array(list(itertools.product(range(-N,N+1), repeat=4)), dtype=float)
    Q = np.einsum('ni,ij,nj->n', grid, tau, grid)
    w = tau @ a; c0 = a @ (tau @ a)
    q = Q + 2.0*(grid @ w) + c0
    return np.sum(np.exp(2j*np.pi*(grid @ b + a @ b)) * np.exp(1j*np.pi*q))
even_chars = [(mp,mpp) for mp in range(16) for mpp in range(16) if bin(mp&mpp).count('1')%2==0]
th = {c: theta(c,tau) for c in even_chars}
med = np.median([abs(th[c]) for c in even_chars])
r = {eps: abs(P[eps]/P[0]) for eps in P if eps != 0}
full, partial = [], []
for anchor in even_chars:
    if abs(th[anchor]) < 1e-8*med: continue
    ratios = {c: abs(th[c])**4/abs(th[anchor])**4 for c in even_chars if c != anchor and abs(th[c]) > 1e-8*med}
    matched = 0
    for eps, rv in r.items():
        clos = min(abs(ratios[c]-float(rv)) for c in ratios)
        if clos < 1e-6*float(rv): matched += 1
    (full if matched==15 else partial).append((matched, anchor))
print("anchors giving a FULL 15/15 match: %d  -> %s" % (len(full), [format(a[1][0],'04b')+';'+format(a[1][1],'04b') for a in full]))
print("best partial matches elsewhere: %s" % sorted(partial)[-3:])
# how discriminative is the test? shuffle the P values and count full matches
import random
vals = list(P.values()); random.seed(1)
hits = 0
for trial in range(20):
    random.shuffle(vals)
    r2 = {i: abs(vals[i]/vals[0]) for i in range(1,16)}
    for anchor in even_chars:
        if abs(th[anchor]) < 1e-8*med: continue
        ratios = {c: abs(th[c])**4/abs(th[anchor])**4 for c in even_chars if c != anchor and abs(th[c]) > 1e-8*med}
        m2 = sum(1 for eps,rv in r2.items() if min(abs(ratios[c]-float(rv)) for c in ratios) < 1e-6*float(rv))
        if m2 == 15: hits += 1
print("control: shuffled-P full matches over 20 random shuffles x 136 anchors: %d (expect ~0)" % hits)
