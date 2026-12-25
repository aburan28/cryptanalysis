"""Test structural variants of the Richelot quadratics:
  raw  : g1 = cross(f2,f3)                      (failed previously)
  c04  : (g0, 4*g1, g2)  per raw cross product  (symmetric-matrix convention)
  c40  : (4*g0, g1, 4*g2)
  madj : quadratic of the symmetric matrix adj(Q2)Q3 + adj(Q3)Q2
             (Q_i = [[a_i, b_i/2],[b_i/2, c_i]], poly a X^2 + 2b XZ + c Z^2)
Constants: y^2 = mu * prod(g) / delta^e, mu in {1,2,1/2}, e in {0,1}.
Also: symmetric-matrix delta: dHat = det of [[a_i, b_i/2],[...]] rows -> delta/8.
"""
import random, sys
sys.path.insert(0, '.')
from richlib import *

rng = random.Random(20261129)

def raw_cross(Fq, fs):
    K = Fq
    g = (cross3(K, fs[1], fs[2]), cross3(K, fs[2], fs[0]), cross3(K, fs[0], fs[1]))
    delta = det3(K, fs[0], fs[1], fs[2])
    return g, delta

def variant(Fq, fs, kind):
    g, delta = raw_cross(Fq, fs)
    q = Fq.q
    if kind == 'raw':
        return g, delta, delta
    if kind == 'c04':
        g2 = tuple((t[0], (4 * t[1]) % q, t[2]) for t in g)
        return g2, delta, delta
    if kind == 'c40':
        g2 = tuple(((4 * t[0]) % q, t[1], (4 * t[2]) % q) for t in g)
        return g2, delta, delta
    if kind == 'madj':
        # Q_i = [[a, b/2],[b/2, c]] ; M = adj(Q_j) Q_k + adj(Q_k) Q_j
        K = Fq
        out = []
        for (jj, kk) in ((1, 2), (2, 0), (0, 1)):
            a1, b1, c1 = fs[jj]; a2, b2, c2 = fs[kk]
            h11, h12, h22 = a1, K.div(b1, 2), c1
            k11, k12, k22 = a2, K.div(b2, 2), c2
            # adj(Q1) = [[h22, -h12],[-h12, h11]]
            def mmul(A, B):
                return ((A[0][0]*B[0][0]+A[0][1]*B[1][0], A[0][0]*B[0][1]+A[0][1]*B[1][1]),
                        (A[1][0]*B[0][0]+A[1][1]*B[1][0], A[1][0]*B[0][1]+A[1][1]*B[1][1]))
            def madd(A, B):
                return ((A[0][0]+B[0][0], A[0][1]+B[0][1]), (A[1][0]+B[1][0], A[1][1]+B[1][1]))
            A1 = ((h22, -h12), (-h12, h11)); A2 = ((k22, -k12), (-k12, k11))
            Q1 = ((h11, h12), (h12, h22)); Q2 = ((k11, k12), (k12, k22))
            M = madd(mmul(A1, Q2), mmul(A2, Q1))
            # poly: M11 X^2 + 2 M12 XZ + M22 Z^2 -> (M11, 2 M12, M22)
            out.append((M[0][0] % q, (2 * M[0][1]) % q, M[1][1] % q))
        # symmetric-matrix delta
        dHat = det3(K, *[tuple([t[0], K.div(t[1], 2), t[2]]) for t in fs])
        return tuple(out), dHat, delta
    raise ValueError(kind)

def codomain_poly(Fq, g, lam):
    K = Fq
    sext = [K.one]
    for t in g: sext = pmul(K, sext, list(t))
    return pscale(K, sext, lam)

samples = {}
for q in (3, 5, 7):
    Fq = PrimeField(q)
    ss = []
    while len(ss) < 10:
        fs = [(rng.randrange(q), rng.randrange(q), rng.randrange(q)) for _ in range(3)]
        F = [Fq.one]
        for t in fs: F = pmul(Fq, F, list(t))
        if pdeg(F) != 6 or not is_squarefree(Fq, F): continue
        ss.append((fs, F))
    samples[q] = ss

print("variant scan (10 sextic samples per q, point counts i=1..4):")
for kind in ('raw', 'c04', 'c40', 'madj'):
    for e in (0, 1):
        for muv in (1, 2, None):
            tot = ok = sf = 0
            for q, ss in samples.items():
                Fq = PrimeField(q)
                for (fs, F) in ss:
                    g, dl, draw = variant(Fq, fs, kind)
                    if dl == Fq.zero: continue
                    mu = Fq.from_int(muv) if muv is not None else Fq.inv(2)
                    lam = mu if e == 0 else Fq.div(mu, dl)
                    G = codomain_poly(Fq, g, lam)
                    tot += 1
                    if not is_squarefree(Fq, G) or pdeg(G) < 5: continue
                    sf += 1
                    m = all(count_points(Fq, F, i) == count_points(Fq, G, i) for i in (1,2,3,4))
                    ok += 1 if m else 0
            tag = f"{kind:5s} e={e} mu={str(muv):4s}"
            print(f"  {tag}: pass {ok}/{tot} (squarefree codomains {sf}/{tot})")
