"""Debug missing reverse edges: for a directed edge A->B, examine all stable
synthemes at B, their delta, and codomains, to see why B->A is not produced."""
import sys, math, json
from collections import defaultdict
sys.path.insert(0, '.')
from richlib import *

q = 3
Fq = PrimeField(q)
mats = transform_matrices(q)
NU = [n for n in range(1, q) if not Fq.is_square(n)][0]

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
    rho = [len(pts) - 1 if p is None else index[K.frob(p)] for p in pts]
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

data = json.load(open('taskB_q3.json'))
directed = [(tuple(a), tuple(b)) for (a, b, t, s) in data['directed']]
rev = defaultdict(set)
for (s, t) in directed: rev[s].add(t)
missing = [(s, t) for (s, t) in directed if s not in rev.get(t, set())]
print("missing reverse pairs:", len(missing))
for (A, B) in missing[:4]:
    print("\n=== A =", list(A), " -> B =", list(B))
    FB = poly_from_vec7(B)
    facs = factor_degrees(Fq, FB)
    K, pts, rho = roots_and_rho(FB, facs)
    stable, splittable = stable_synthemes(rho)
    print("  B type:", tuple(sorted([len(f)-1 for f in facs], reverse=True)),
          "stable synthemes:", stable)
    for si in stable:
        f3 = syntheme_quadratics(K, pts, SYNTHEMES[si])
        (g, delta) = richelot_g(K, *f3)
        if delta == K.zero:
            print("    syntheme", si, ": delta=0 (dropped as product codomain)")
            continue
        sext = [K.one]
        for g_ in g: sext = pmul(K, sext, list(g_))
        sext = pscale(K, sext, K.inv(delta))
        ints = [K.int_of(c) for c in sext if K.is_const(c)]
        G = poly_from_vec7(ints)
        cands = []
        for GG in (G, [Fq.mul(NU, c) for c in G]):
            cG = canon_one(GG)
            cands.append(list(cG))
        hit = any(tuple(c) == A for c in cands)
        print("    syntheme", si, ": codomain canon", cands[0][:7], "hit A:", hit,
              "selfloop:", cands[0] == B)
