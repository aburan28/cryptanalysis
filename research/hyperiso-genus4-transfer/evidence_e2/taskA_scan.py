"""TASK A, step 1: determine the correct Richelot codomain formula empirically.

Candidates: codomain y^2 = mu_extra * g1 g2 g3 / delta^e   (e in {0,1},
mu_extra in {1,2,1/2}) and structural variants of the cross product.
A candidate is correct iff #C(F_{q^i}) = #C'(F_{q^i}) for i=1..4 on ALL samples.
"""
import random, sys
sys.path.insert(0, '.')
from richlib import *

rng = random.Random(20261129)

def random_splitting(Fq, rng, deg=6):
    """random (f1,f2,f3) quadratic triples over F_q with squarefree product."""
    q = Fq.q
    while True:
        fs = []
        for _ in range(3):
            if deg == 6:
                fs.append((rng.randrange(q), rng.randrange(q), rng.randrange(q)))
            else:  # quintic model: one linear factor
                fs.append((0, 1, rng.randrange(q)))
        if deg == 5:
            # two quadratics, one linear
            fs = [fs[0],
                  (rng.randrange(q), rng.randrange(q), rng.randrange(q)),
                  (rng.randrange(q), rng.randrange(q), rng.randrange(q))]
        polys = [list(f) for f in fs]
        F = [Fq.one]
        for p in polys: F = pmul(Fq, F, p)
        if pdeg(F) not in (5, 6): continue
        if not is_squarefree(Fq, F): continue
        K = Fq
        (g, delta) = richelot_g(K, fs[0], fs[1], fs[2])
        if delta == K.zero: continue
        return fs, F, delta

def cross3_alt(K, u, v):
    """wrong structure: middle coefficient sign flipped."""
    a1, b1, c1 = u; a2, b2, c2 = v
    return (K.sub(K.mul(b1, c2), K.mul(c1, b2)),
            K.sub(K.mul(a1, c2), K.mul(c1, a2)),      # a1 c2 - c1 a2  (sign flip)
            K.sub(K.mul(a1, b2), K.mul(b1, a2)))

def codomain(Fq, fs, e, mu, structure='std'):
    K = Fq; q = Fq.q
    cross = cross3 if structure == 'std' else cross3_alt
    g1 = cross(K, fs[1], fs[2]); g2 = cross(K, fs[2], fs[0]); g3 = cross(K, fs[0], fs[1])
    delta = det3(K, fs[0], fs[1], fs[2])
    if delta == K.zero: return None, delta
    lam = mu if e == 0 else K.div(mu, delta)
    sext = [K.one]
    for g in (g1, g2, g3): sext = pmul(K, sext, list(g))
    return pscale(K, sext, lam), delta

def counts_match(Fq, F, G):
    for i in (1, 2, 3, 4):
        if count_points(Fq, F, i) != count_points(Fq, G, i): return False, i
    return True, None

# ---------------- candidate scan ----------------
QS = [3, 5, 7, 11, 13]
NSAMP = 12
results = {}   # (structure,e,mu) -> total passes / total
samples = {}
for q in QS:
    Fq = PrimeField(q)
    samples[q] = [random_splitting(Fq, rng, 6) for _ in range(NSAMP)]
    # make sure the sample set discriminates square classes: report delta squareness
    nsq = sum(1 for (fs, F, d) in samples[q] if not Fq.is_square(d))
    print(f"q={q}: {NSAMP} sextic samples, delta non-square in {nsq}")

for structure in ('std', 'alt'):
    for e in (0, 1):
        for muv in (1, 2, None):
            key = (structure, e, muv)
            tot = ok = 0
            for q in QS:
                Fq = PrimeField(q)
                mu = Fq.from_int(muv) if muv is not None else Fq.inv(2)
                for (fs, F, d) in samples[q]:
                    G, delta = codomain(Fq, fs, e, mu, structure)
                    if G is None: continue
                    if not is_squarefree(Fq, G): continue   # (tracked separately below)
                    m, _ = counts_match(Fq, F, G)
                    tot += 1; ok += 1 if m else 0
            results[key] = (ok, tot)

print("\ncandidate scan (sextic samples):")
for k, v in sorted(results.items(), key=lambda kv: str(kv[0])):
    print(f"  structure={k[0]:4s} delta_exp={k[1]} mu={str(k[2]):4s} : {v[0]}/{v[1]}")

# ---------------- squarefree check for the best candidate ----------------
best = max(results, key=lambda k: results[k][0])
print("\nbest candidate:", best)
bad_sf = 0; tot = 0
for q in QS:
    Fq = PrimeField(q)
    for (fs, F, d) in samples[q]:
        G, delta = codomain(Fq, fs, best[1], Fq.from_int(best[2]) if best[2] else Fq.inv(2), best[0])
        if G is None: continue
        tot += 1
        if not is_squarefree(Fq, G): bad_sf += 1
print(f"codomain non-squarefree with delta!=0: {bad_sf}/{tot} (theory predicts 0)")

# ---------------- quintic models with the best candidate ----------------
nok = 0; ntot = 0
for q in QS:
    Fq = PrimeField(q)
    for _ in range(8):
        fs, F, d = random_splitting(Fq, rng, 5)
        G, delta = codomain(Fq, fs, best[1], Fq.from_int(best[2]) if best[2] else Fq.inv(2), best[0])
        if G is None: continue
        if not is_squarefree(Fq, G): continue
        m, i = counts_match(Fq, F, G)
        ntot += 1; nok += 1 if m else 0
print(f"quintic-model samples with best candidate: {nok}/{ntot} pass")
