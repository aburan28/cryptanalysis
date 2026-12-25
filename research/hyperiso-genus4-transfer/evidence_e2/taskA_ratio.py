"""Relate the identity-solution codomain to the raw cross-product codomain:
is  true_sextic / cross_product_sextic  a scalar?  Which one (as a function of delta)?
"""
import random, sys
from collections import defaultdict
sys.path.insert(0, '.')
from richlib import *
from richlib import _trim
from taskA_derive import solve_richelot_identity, product_sextic

rng = random.Random(99)

def passing_solution_product(Fq, fs, F):
    """return one solution's g-product sextic (any passing one)."""
    target = [count_points(Fq, F, i) for i in (1,2,3,4)]
    for pairing in [(0,1,2),(0,2,1),(1,2,0)]:
        for nu in range(1, Fq.q):
            for (g, c2) in solve_richelot_identity(Fq, fs, pairing, nu):
                G0 = product_sextic(Fq, g)
                if pdeg(G0) < 5 or not is_squarefree(Fq, G0): continue
                for muc in (1, 2, Fq.inv(2)):
                    G = pscale(Fq, G0, muc)
                    if all(count_points(Fq, G, i) == target[i-1] for i in (1,2,3,4)):
                        return G, (pairing, nu, c2, muc, g)
    return None, None

for q in (5, 7, 3):
    Fq = PrimeField(q)
    stats = defaultdict(int)
    nprop = 0; ntot = 0
    for _ in range(8):
        while True:
            fs = [(rng.randrange(q), rng.randrange(q), rng.randrange(q)) for _ in range(3)]
            F = [Fq.one]
            for t in fs: F = pmul(Fq, F, list(t))
            if pdeg(F) == 6 and is_squarefree(Fq, F): break
        G, meta = passing_solution_product(Fq, fs, F)
        if G is None:
            print(f"q={q}: NO passing solution for F={F} fs={fs}"); continue
        # raw cross product
        graw = (cross3(Fq, fs[1], fs[2]), cross3(Fq, fs[2], fs[0]), cross3(Fq, fs[0], fs[1]))
        delta = det3(Fq, *fs)
        Pc = product_sextic(Fq, graw)
        ntot += 1
        # proportional?
        if [c for c in _trim(Fq, Pc)] and pdeg(Pc) == pdeg(G):
            # find scalar: ratio of leading coeffs
            lead = Fq.div(G[-1], Pc[-1])
            prop = all(Fq.mul(Pc[i] if i < len(Pc) else 0, lead) == (G[i] if i < len(G) else 0)
                       for i in range(7))
            if prop and delta != 0:
                nprop += 1
                for e in range(-2, 3):
                    # square-class of ratio * delta^e
                    val = lead
                    if e >= 0: val = Fq.mul(val, pow(delta % q, e, q))
                    else: val = Fq.mul(val, pow(pow(delta % q, q-2, q), -e, q))
                    sq = Fq.is_square(val)
                    for extra, name in ((1,'1'), (2,'2'), (Fq.inv(2),'1/2')):
                        v2 = Fq.mul(val, extra)
                        if Fq.is_square(v2): stats[(e, name)] += 1
        else:
            print(f"q={q}: NOT proportional: G={G} Pc={Pc}")
    print(f"q={q}: proportional {nprop}/{ntot}")
    for k in sorted(stats): print("   ratio*delta^e * extra square in:", k, stats[k], "/", nprop)
