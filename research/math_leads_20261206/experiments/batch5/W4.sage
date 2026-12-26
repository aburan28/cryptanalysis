# W4: sixth-moment ranking of interval bases
import time
p = 2147483647; n = 2147487637
F = GF(p); E = EllipticCurve(F, [-3, 21])
G = E.gens()[0]
gp.eval("Ep = ellinit([0,0,0,-3,21], %d)" % p)
SHIFTS = [1, 200000, 400000, 600000, 800000]
import random
random.seed(int(5))
bases = {}
t0 = time.time()
for s in SHIFTS:
    pts = []
    for x in range(s, s + 1536):
        v = (x^3 - 3*x + 21) % p
        if v == 0: continue
        if kronecker(v, p) == 1:
            y = int(pow(v, (p+1)//4, p))
            if int(y)^2 % p != v: continue
            l = gp.eval("elllog(Ep, [%d, %d], [%d, %d])" % (x, y, int(G[0]), int(G[1])))
            pts.append(int(l))
    bases[s] = pts
    print("shift", s, "base size", len(pts), "elapsed", round(time.time()-t0,1))
import statistics
results = []
for s, L in bases.items():
    B = len(L)
    S2 = set()
    for a in L:
        for b in L:
            S2.add((a + b) % n)
    reps = []
    for _ in range(10000):
        tt = random.randrange(n)
        r = sum(1 for l in L if (tt - l) % n in S2)
        reps.append(r)
    cov = sum(1 for r in reps if r >= 1) / 10000
    m2 = sum(r*r for r in reps)/len(reps)
    m3 = sum(r**3 for r in reps)/len(reps)
    lam = B * len(S2) / n
    results.append((s, B, cov, m2, m3, lam))
    print("shift %d: B=%d coverage=%.4f E[r2]=%.4f (poisson %.4f) E[r3]=%.4f (poisson %.4f)" % (s, B, cov, m2, lam+lam*lam, m3, lam+3*lam*lam+lam**3))
# Spearman rank correlation moment vs coverage
def rank(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0]*len(v)
    for i, idx in enumerate(order): r[idx] = i
    return r
m2s = [r[3] for r in results]; covs = [r[2] for r in results]
rm, rc = rank(m2s), rank(covs)
d2 = sum((a-b)**2 for a, b in zip(rm, rc))
m = len(results)
rho_s = 1 - 6*d2/(m*(m*m-1))
print("Spearman(E[r^2], coverage) =", rho_s)
