"""Test the 'rev' structure: g_i = reversed coefficient triple of the raw cross
product (the adjoint w.r.t. the apolar pairing on binary quadratics).
Constants: y^2 = mu * prod(g) / delta^e."""
import random, sys
sys.path.insert(0, '.')
from richlib import *

rng = random.Random(4242)

def samples_for(q, n, deg=6, seed_offset=0):
    Fq = PrimeField(q)
    r = random.Random(1000 + seed_offset)
    out = []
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
        out.append((fs, F))
    return out

print("rev-structure scan (10 samples per q, point counts i=1..4):")
for deg in (6, 5):
    for q in (3, 5, 7, 11, 13):
        Fq = PrimeField(q)
        ss = samples_for(q, 10, deg)
        for e in (0, 1):
            for muv in (1, 2, None):
                tot = ok = sf = 0
                for (fs, F) in ss:
                    K = Fq
                    graw = (cross3(K, fs[1], fs[2]), cross3(K, fs[2], fs[0]), cross3(K, fs[0], fs[1]))
                    delta = det3(K, *fs)
                    if delta == K.zero: continue
                    grev = tuple((t[2], t[1], t[0]) for t in graw)
                    drev = det3(K, *grev)
                    mu = Fq.from_int(muv) if muv is not None else Fq.inv(2)
                    dl = delta if e == 1 else K.one
                    lam = K.div(mu, dl)
                    G = [K.one]
                    for t in grev: G = pmul(K, G, list(t))
                    G = pscale(K, G, lam)
                    tot += 1
                    if pdeg(G) < 5 or not is_squarefree(Fq, G): continue
                    sf += 1
                    if all(count_points(Fq, F, i) == count_points(Fq, G, i) for i in (1,2,3,4)):
                        ok += 1
                print(f"  deg={deg} q={q:2d} e={e} mu={str(muv):4s}: pass {ok}/{tot} (squarefree {sf}/{tot})")
