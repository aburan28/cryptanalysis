"""Inspect (a) delta=0 kernels in non-split Weil classes, (b) the missing
reverse-edge pair at q=3."""
import sys, math
from collections import defaultdict
sys.path.insert(0, '.')
from richlib import *

q = 3
Fq = PrimeField(q)
mats = transform_matrices(q)
NU = 2  # non-square mod 3

def canon_one(F):
    vec = tuple(list(F) + [0] * (7 - len(F)))
    return min({apply_mat(q, m, vec) for (_, _, m) in mats})

def poly_from_vec7(v):
    v = list(v)
    while v and v[-1] == 0: v.pop()
    return v

def roots_and_rho(F, facs):
    L = 1
    for f in facs:
        d = len(f) - 1
        L = L * d // math.gcd(L, d)
    K = make_field(q, L)
    fp = [K.from_int(c) for c in F]
    pts = [e for e in iter_elements(K) if peval(K, fp, e) == K.zero]
    assert len(pts) == pdeg(F)
    if pdeg(F) == 5: pts.append(None)
    index = {p: i for i, p in enumerate(pts)}
    return K, pts, [len(pts) - 1 if p is None else index[K.frob(p)] for p in pts]

def synq(K, pts, syn):
    out = []
    for (i, j) in (tuple(s) for s in syn):
        pi, pj = pts[i], pts[j]
        if pi is None or pj is None:
            r = pj if pi is None else pi
            out.append((K.zero, K.one, K.neg(r)))
        else:
            out.append((K.one, K.neg(K.add(pi, pj)), K.mul(pi, pj)))
    return out

def splits_into_elliptic(a1, a2, q):
    for b in range(-10, 11):
        if 2 * q + b * (a1 - b) == a2: return True
    return False

# enumerate all curves, find delta=0 kernels and their classes
classes = canon_and_orbits(q, mats)
mism = []
for c7 in sorted(classes):
    F = poly_from_vec7(c7)
    facs = factor_degrees(Fq, F)
    ctype = tuple(sorted([len(f) - 1 for f in facs] + ([1] if pdeg(F) == 5 else []), reverse=True))
    if expected_stable_by_type().get(ctype, (0, 0))[0] == 0: continue
    K, pts, rho = roots_and_rho(F, facs)
    stable, _ = stable_synthemes(rho)
    (a1, a2), _ = weil_poly_from_curve(Fq, F)
    isp = splits_into_elliptic(a1, a2, q)
    for si in stable:
        f3 = synq(K, pts, SYNTHEMES[si])
        (g, delta) = richelot_g(K, *f3)
        if delta == K.zero and not isp:
            mism.append((c7, si, ctype, (a1, a2), f3))
print("delta=0 kernels in non-split classes at q=3:", len(mism))
for (c7, si, ctype, w, f3) in mism:
    print("  curve", list(c7), "type", ctype, "weil", w, "syntheme", si)
    # show the quadratics (over K) and check linear dependence over F_3
    FqK = Fq
    ints = []
    for t in f3:
        ints.append([K.int_of(c) if K.is_const(c) else None for c in t])
    print("    quadratics:", ints)

# missing reverse pair: A -> B
A = [0, 1, 0, 0, 0, 0, 1]; B = [0, 1, 0, 0, 0, 0, 2]
print("\nmissing reverse: A=", A, " B=", B)
FA = poly_from_vec7(A); FB = poly_from_vec7(B)
for (name, F) in (("A", FA), ("B", FB)):
    facs = factor_degrees(Fq, F)
    ctype = tuple(sorted([len(f) - 1 for f in facs] + ([1] if pdeg(F) == 5 else []), reverse=True))
    K, pts, rho = roots_and_rho(F, facs)
    stable, spl = stable_synthemes(rho)
    (a1, a2), _ = weil_poly_from_curve(Fq, F)
    print(f"  {name}: type {ctype} weil {(a1,a2)} stable {stable} splittable {spl}")
    for si in stable:
        f3 = synq(K, pts, SYNTHEMES[si])
        (g, delta) = richelot_g(K, *f3)
        if delta == K.zero:
            print(f"    {name} syntheme {si}: delta=0, quadratics:",
                  [[K.int_of(c) if K.is_const(c) else 'ext' for c in t] for t in f3])
            continue
        sext = [K.one]
        for g_ in g: sext = pmul(K, sext, list(g_))
        sext = pscale(K, sext, K.inv(delta))
        G = poly_from_vec7([K.int_of(c) for c in sext])
        outs = []
        for GG in (G, [Fq.mul(NU, c) for c in G]):
            outs.append(list(canon_one(GG)))
        print(f"    {name} syntheme {si}: codomain cands {outs}")
