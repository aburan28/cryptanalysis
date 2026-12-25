"""Validate the Bezoutian Richelot formula:
    g1 = Bez(f2,f3), g2 = Bez(f1,f3), g3 = Bez(f1,f2)
    Bez(u,v) = (u_a v_b - u_b v_a, 2(u_a v_c - u_c v_a), u_b v_c - u_c v_b)
             = (cross[2], -2*cross[1], cross[0])  of the raw cross product.
Codomain: y^2 = mu * g1 g2 g3  (mu in {1,2} square classes; also delta variants).
"""
import random, sys
sys.path.insert(0, '.')
from richlib import *

def bez(Fq, u, v):
    a1, b1, c1 = u; a2, b2, c2 = v
    return (Fq.sub(Fq.mul(a1, b2), Fq.mul(a1, 0) + Fq.mul(b1, a2) * 0) if False else
            Fq.sub(Fq.mul(a1, b2), Fq.mul(b1, a2)),
            Fq.mul(Fq.sub(Fq.mul(a1, c2), Fq.mul(c1, a2)), 2),
            Fq.sub(Fq.mul(b1, c2), Fq.mul(c1, b2)))

def richelot_bez(Fq, fs):
    g1 = bez(Fq, fs[1], fs[2])
    g2 = bez(Fq, fs[0], fs[2])
    g3 = bez(Fq, fs[0], fs[1])
    delta = det3(Fq, *fs)
    return (g1, g2, g3), delta

def make_samples(q, n, deg, seed):
    Fq = PrimeField(q); r = random.Random(seed); out = []
    while len(out) < n:
        if deg == 6:
            fs = [(r.randrange(q), r.randrange(q), r.randrange(q)) for _ in range(3)]
        else:
            fs = [(0, 1, r.randrange(q)),
                  (r.randrange(q), r.randrange(q), r.randrange(q)),
                  (r.randrange(q), r.randrange(q), r.randrange(q))]
        F = [Fq.one]
        for t in fs: F = pmul(Fq, F, list(t))
        if pdeg(F) != deg or not is_squarefree(Fq, F): continue
        g, delta = richelot_bez(Fq, fs)
        if delta == Fq.zero: continue
        out.append((fs, F, g, delta))
    return out

print("Bezoutian formula scan: point counts i=1..4")
for deg in (6, 5):
    for q in (3, 5, 7, 11, 13, 17):
        Fq = PrimeField(q)
        ss = make_samples(q, 14, deg, 30000 + q)
        line = []
        for (e, muv) in ((0, 1), (0, 2), (1, 1), (1, 2)):
            tot = ok = sf = 0
            for (fs, F, g, delta) in ss:
                mu = Fq.from_int(muv)
                lam = mu if e == 0 else Fq.div(mu, delta)
                G = [Fq.one]
                for t in g: G = pmul(Fq, G, list(t))
                G = pscale(Fq, G, lam)
                tot += 1
                if pdeg(G) < 5 or not is_squarefree(Fq, G): continue
                sf += 1
                if all(count_points(Fq, F, i) == count_points(Fq, G, i) for i in (1,2,3,4)):
                    ok += 1
            line.append(f"e={e},mu={muv}: {ok}/{tot}(sf {sf})")
        print(f"  deg={deg} q={q:2d}: " + "  ".join(line))
