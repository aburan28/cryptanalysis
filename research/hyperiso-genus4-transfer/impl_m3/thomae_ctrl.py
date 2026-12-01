# proper control: Thomae fourth powers from DIFFERENT branch points must NOT match
from fractions import Fraction
import numpy as np, itertools, json, random
d = json.load(open("g4_data.json"))
tau = np.array([[complex(s.replace(" ","").replace("+-","-")) for s in row] for row in d["omega"]])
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
def thomae(a):
    def Dfun(eps):
        T = set([2*(k+1)-1 if eps[k]==0 else 2*(k+1) for k in range(4)])
        dd = Fraction(1)
        for i in T:
            for j in set(range(1,10))-T: dd *= (a[i-1]-a[j-1])
        return dd
    return [Fraction((-1)**sum([(m>>k)&1 for k in range(4)]))/Dfun([(m>>k)&1 for k in range(4)]) for m in range(16)]
random.seed(5)
tot_hits = 0; trials = 12
for trial in range(trials):
    a2 = random.sample(range(-40, 40), 9)
    P2 = thomae(a2)
    r2 = [abs(P2[m]/P2[0]) for m in range(1,16)]
    best = 0
    for anchor in even_chars:
        if abs(th[anchor]) < 1e-8*med: continue
        ratios = [abs(th[c])**4/abs(th[anchor])**4 for c in even_chars if c != anchor and abs(th[c]) > 1e-8*med]
        mm = sum(1 for rv in r2 if min(abs(x-float(rv)) for x in ratios) < 1e-6*float(rv))
        best = max(best, mm)
    print("control trial %d (branch points %s): best match %d/15" % (trial, a2[:4], best))
    tot_hits += (best == 15)
print("full matches with WRONG branch points: %d/%d (expect 0)" % (tot_hits, trials))
