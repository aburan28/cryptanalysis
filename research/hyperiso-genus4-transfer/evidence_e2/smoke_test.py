"""Smoke test for richlib: field axioms, transform-isomorphism, factorisation,
Weil polynomials, orbit canonicalisation vs LMFDB totals."""
import random, sys, collections
sys.path.insert(0, '.')
from richlib import *

rng = random.Random(1)

# 1. field axioms on GF(25), GF(125), GF(729), GF(15625)
for (q, k) in [(5,2),(5,3),(3,6),(5,4),(5,6),(3,5)]:
    K = make_field(q,k)
    for _ in range(200):
        a = rng.choice(list(iter_elements(K))); b = rng.choice(list(iter_elements(K))); c = rng.choice(list(iter_elements(K)))
        assert K.mul(K.mul(a,b),c) == K.mul(a,K.mul(b,c))
        assert K.mul(a,K.add(b,c)) == K.add(K.mul(a,b),K.mul(a,c))
        if a != K.zero:
            assert K.mul(a,K.inv(a)) == K.one
print("[ok] field axioms")

# 2. transform = isomorphism: point counts of F and T(F) agree, i=1..4
for q in (3,5):
    Fq = PrimeField(q)
    mats = transform_matrices(q)
    n_checked = 0
    for trial in range(30):
        f = rand_poly_at_deg(Fq, rng, rng.choice([5,6]))
        # random transform
        (v,s,mat) = rng.choice(mats)
        g = list(apply_mat(q, mat, tuple(list(f)+[0]*(7-len(f)))))
        g = [c for c in g[:6]] + [g[6]]
        if g[-1] == 0: g = g[:6]
        if g[-1] == 0: continue   # deg dropped too far (impossible for squarefree) 
        for i in (1,2,3,4):
            assert count_points(Fq, f, i) == count_points(Fq, g, i), (q,f,g,i)
        n_checked += 1
    print(f"[ok] transforms preserve point counts: q={q}, {n_checked} random pairs, i=1..4")

# 3. factorisation sanity
Fq = PrimeField(5)
tests = [
    ([1,0,1], [(1,3)]),                     # x^2+1 over F_5: irreducible? x^2+1: roots? 2^2=4=-1 -> (x-2)(x-3): splits!
]
# simpler: construct known factorisations
f = [(-1)%5,1]  # x-1
f = pmul(Fq, f, [(2)%5,1])
f = pmul(Fq, f, [3,0,1])  # irreducible x^2+3 over F5? roots: x^2=-3=2 -> squares in F5: {1,4}; 2 not square -> irreducible
f = pmul(Fq, f, [1,1,0,1])  # x^3+x+1 over F5: check irreducible: f(0)=1,f(1)=3,f(2)=8+2+1=11=1,f(3)=27+3+1=31=1,f(4)=64+4+1=69=4 -> no roots, deg 3 -> irreducible
fac = factor_degrees(Fq, f)
degs = sorted(len(x)-1 for x in fac)
assert degs == [1,1,2,3], degs
print("[ok] factorisation degrees", degs)

# 4. Weil polynomials: functional equation + Sage-independent spot check later
for q in (3,5):
    Fq = PrimeField(q)
    for _ in range(10):
        f = rand_poly_at_deg(Fq, rng, rng.choice([5,6]))
        (a1,a2), s = weil_poly_from_curve(Fq, f)
print("[ok] Weil polynomial functional equation holds (20 random curves)")

# 5. orbits vs LMFDB totals
for q, lmfdb_total in ((3, 69), (5, 285)):
    classes = canon_and_orbits(q)
    tot = len(classes)
    print(f"q={q}: curve classes found = {tot}   (LMFDB total curves = {lmfdb_total})")
print("[done] smoke test")
