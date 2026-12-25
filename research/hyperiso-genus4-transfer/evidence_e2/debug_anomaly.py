"""Debug the two tier-1 Weil-mismatch anomalies at q=3."""
import sys, math
sys.path.insert(0, '.')
from richlib import *

def roots_and_rho(q, F, facs):
    Fq = PrimeField(q)
    L = 1
    for f in facs:
        d = len(f) - 1
        L = L * d // math.gcd(L, d)
    K = make_field(q, L)
    fp = [K.from_int(c) for c in F]
    pts = []
    for e in iter_elements(K):
        if peval(K, fp, e) == K.zero:
            pts.append(e)
    assert len(pts) == pdeg(F)
    if pdeg(F) == 5:
        pts.append(None)
    index = {p: i for i, p in enumerate(pts)}
    rho = []
    for p in pts:
        if p is None: rho.append(len(pts) - 1); continue
        rho.append(index[K.frob(p)])
    return K, pts, rho

def syntheme_quadratics(K, pts, syn):
    out = []
    for (i, j) in (tuple(s) for s in syn):
        pi, pj = pts[i], pts[j]
        if pi is None or pj is None:
            r = pj if pi is None else pi
            out.append((K.zero, K.one, K.neg(r)))
        else:
            out.append((K.one, K.neg(K.add(pi, pj)), K.mul(pi, pj)))
    return out

q = 3
Fq = PrimeField(q)
mats = transform_matrices(q)

def canon_one(F):
    vec = tuple(list(F) + [0] * (7 - len(F)))
    return min({apply_mat(q, m, vec) for (_, _, m) in mats})

def investigate(F):
    print("F =", F)
    facs = factor_degrees(Fq, F)
    print("factors:", facs, "type:", tuple(sorted([len(f)-1 for f in facs], reverse=True)))
    K, pts, rho = roots_and_rho(q, F, facs)
    print("rho:", rho)
    stable, splittable = stable_synthemes(rho)
    print("stable:", stable, "splittable:", splittable)
    (a1, a2), _ = weil_poly_from_curve(Fq, F)
    print("weil src:", (a1, a2))
    for si in splittable:
        syn = SYNTHEMES[si]
        print(" syntheme", si, [tuple(s) for s in syn])
        fs = syntheme_quadratics(K, pts, syn)
        fsFq = []
        for t in fs:
            assert all(K.is_const(c) for c in t)
            fsFq.append(tuple(K.int_of(c) for c in t))
        print("   quadratics over F_q:", fsFq)
        prod = [1]
        for t in fsFq: prod = pmul(Fq, prod, list(t))
        print("   product of quadratics:", prod, " vs F:", F)
        (g, delta) = richelot_g(Fq, *fsFq)
        print("   delta:", delta)
        if delta == 0:
            print("   delta=0 -> product codomain"); continue
        G, _, _ = richelot_codomain(Fq, *fsFq)
        print("   codomain G:", G)
        (b1, b2), _ = weil_poly_from_curve(Fq, G)
        print("   weil codomain:", (b1, b2))
        print("   counts src:", [count_points(Fq, F, i) for i in (1,2,3,4)])
        print("   counts tgt:", [count_points(Fq, G, i) for i in (1,2,3,4)])

investigate([0, 1, 0, 2, 2, 1, 2])
print()
investigate([2, 0, 2, 0, 2, 0, 2])
