# Validate the genus-2 Thomae dictionary: a_eps^4 = c*(-1)^{wt(eps)}/D_eps,
# D_eps = prod_{i in T_eps, j in {1..5}\T_eps} (b_i-b_j), T_eps = {2k-1 if eps_k=0 else 2k : k=1,2}
# Test the genus-2 level-2 quartic Riemann relations, which are LINEAR in the fourth powers:
#   R1: a_0^4 = a_1^4 + a_2^4 + a_3^4      (and its sign variants)
#   R0: a_0^4 + a_1^4 + a_2^4 + a_3^4 = 0
# Controls: wrong dictionary (swap two coordinates / drop the (-1)^wt / random permutation of T).
import random
p = 1000003  # 3 mod 4
F = GF(p); R.<X> = PolynomialRing(F)
def Dfun(eps, b):
    T = set([2*(k+1)-1 if eps[k]==0 else 2*(k+1) for k in range(2)])
    d = F(1)
    for i in T:
        for j in set(range(1,6))-T: d *= (b[i]-b[j])
    return d
def powers(b, swap=None, use_sign=True):
    out = []
    for m in range(4):
        eps = [(m>>k)&1 for k in range(2)]
        e = list(eps)
        if swap is not None: e = list(eps); e[0],e[1] = e[1],e[0]
        s = (-1)**sum(eps) if use_sign else 1
        out.append(F(s)/Dfun(e, b))
    return out
def test_rel(P):
    # try all homogeneous linear relations +-P0 +-P1 +-P2 +-P3 = 0 with at least one + and one -
    hits = []
    for c0 in (1,-1):
        for c1 in (1,-1):
            for c2 in (1,-1):
                for c3 in (1,-1):
                    if len(set([c0,c1,c2,c3]))==1: continue
                    if c0*P[0]+c1*P[1]+c2*P[2]+c3*P[3] == 0: hits.append((c0,c1,c2,c3))
    return hits
random.seed(int(7))
main_hits = {}
ctrl = {}
for trial in range(8):
    b = [None]+random.sample(range(1, p), 5)
    P = powers(b)
    h = test_rel(P)
    for x in h: main_hits[x] = main_hits.get(x,0)+1
    # controls
    for name, PP in [("swapped-coords", powers(b, swap=True)),
                     ("no-sign", powers(b, use_sign=False)),
                     ("perm-T", [P[0],P[2],P[1],P[3]]),
                     ("neg-one", [-P[1],-P[0],-P[3],-P[2]])]:
        hh = test_rel(PP)
        ctrl[name] = ctrl.get(name,0)+len(hh)
    print("trial %d: relations satisfied by the dictionary: %s" % (trial, h if h else "NONE"))
print("controls (number of spurious relation hits over 8 trials):", ctrl)
