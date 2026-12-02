"""q3_pairproducts.py -- QUESTION 3: the pair-product linearisation, and its exact obstruction.

The C-R relations at z=0 are, with Z[a][b] = Q[a]Q[b],
    ( sum_t chi(t) Z[i+t,j+t] ) ( sum_s chi(s) Z[k+s,l+s] )
  = ( sum_t chi(t) Z[i'+t,j'+t] ) ( sum_s chi(s) Z[k'+s,l'+s] ),
i.e. each relation is a product of two LINEAR forms in Z  ->  QUADRATIC in Z, not linear.
This script
  (A) exhibits the bilinearity and counts how many instances degenerate to a linear relation;
  (B) measures the nullity of the complete linear subsystem (union-find, from linear_relations);
  (C) shows the bookkeeping of the "known data" (the mu_4 ambiguity of every Z_ab) and why the
      pair-product formulation is LARGER than the phase formulation it is meant to replace;
  (D) states the exact obstruction.
"""
import sys, os, json, pickle, random, itertools as it

sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import field, theta_maps as T, riemann as R

P = int(sys.argv[1]) if len(sys.argv) > 1 else 19
F = field.Fq2Field(P)
tr = pickle.load(open("/Volumes/SSD990/llm/tmp/opencode/hyperiso/prodstart/truths_p%d.pkl" % P, "rb"))
Q = tr["Q"]
add4, sub4 = T.add4, R.sub4
T2 = T.T2_CODES

# ---------------------------------------------------------------- (A) bilinearity
print("== (A) every relation is bilinear (not linear) in Z ==")
rng = random.Random(5)
lin = tot = 0
for _ in range(2000):
    m, i, j, k = R.rd4(rng), R.rd4(rng), R.rd4(rng), R.rd4(rng)
    inst = R.instance_from(m, i, j, k, rng.randrange(16))
    i_, j_, k_, l_ = inst[0], inst[1], inst[2], inst[3]
    # aligned (t,s) pairs: {i+t,j+t} == {k+s,l+s} as multisets -> term is Z^2-type, not cross
    aligned = 0
    for t in T2:
        for s in T2:
            A = sorted([add4(i_, t), add4(j_, t)])
            B = sorted([add4(k_, s), add4(l_, s)])
            if A == B:
                aligned += 1
    tot += 1
    if aligned == 256:            # ALL terms aligned <=> relation is linear in Z
        lin += 1
print("random instances: %d ; instances whose expansion has NO cross terms (linear in Z): %d"
      % (tot, lin))
for _ in range(1):
    m, i, j, k = 0, 1, 2, 4
    inst = R.instance_from(m, i, j, k, 1)
    i_, j_, k_, l_ = inst[:4]
    na = sum(1 for t in T2 for s in T2
             if sorted([add4(i_, t), add4(j_, t)]) == sorted([add4(k_, s), add4(l_, s)]))
print("example instance i=%d j=%d k=%d l=%d: %d of 256 expansion terms are aligned (Z^2),"
      " %d are cross products Z_ab Z_cd with {a,b} != {c,d}." % (i_, j_, k_, l_, na, 256 - na))

# explicit example
m, i, j, k = 0, 1, 2, 4
inst = R.instance_from(m, i, j, k, 1)
i_, j_, k_, l_, ip, jp, kp, lp, chi = inst
print("\nexample instance: i=%d j=%d k=%d l=%d (m=%d, chi=%d)" % (i_, j_, k_, l_, m, chi))
cnt_cross = 0
for t in T2[:4]:
    row = []
    for s in T2[:4]:
        A = sorted([add4(i_, t), add4(j_, t)])
        B = sorted([add4(k_, s), add4(l_, s)])
        row.append("Z^2" if A == B else "cross")
        if A != B:
            cnt_cross += 1
print("  4x4 block of the 16x16 term matrix:", row, "... cross terms:", cnt_cross, "of 16")

# ---------------------------------------------------------------- (B) linear subsystem nullity
print("\n== (B) the complete linear subsystem of the relations ==")
parent = list(range(65536))
def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x
def union(a, b):
    ra, rb = find(a), find(b)
    if ra != rb:
        parent[rb] = ra
        return 1
    return 0
fams = set()
for i in range(256):
    bi = T.bpr_of(i)
    for j in range(256):
        if T.bpr_of(j) != bi or add4(i, i) != add4(j, j):
            continue
        fams.add((add4(i, i), add4(i, j)))
edges = 0
for (mm, w) in fams:
    for k in range(256):
        l = sub4(0, add4(w, k))
        edges += union(k * 256 + l, sub4(mm, k) * 256 + sub4(mm, l))
ncomp = len({find(x) for x in range(65536)})
print("families: %d ; linear relations (edges): %d ; orbits of S-positions: %d"
      % (len(fams), edges, ncomp))
print("=> at most %d independent LINEAR conditions on the 65536 values Z[a][b];" % edges)
print("   nullity >= %d (the relations cannot pin Z linearly)." % (65536 - edges))

# ---------------------------------------------------------------- (C) the known data
print("\n== (C) what the known fourth powers say about Z ==")
print("""At level 2, Z_ab = theta_a theta_b.  From theta_a^4 we get theta_a^2 up to sign, hence
Z_ab^2 = theta_a^2 theta_b^2 up to sign, hence Z_ab itself only up to a factor in mu_4.
So each of the C(126,2) = %d pair products is one of 4 values: the pair-product unknown space has
size 4^%d = 2^%d, which is *larger* than the phase space 4^126 = 2^252 it was supposed to replace.
The rank-1 consistency  Z_ab Z_cd = Z_ad Z_cb  is a quadratic (Pluecker) system whose solutions,
projected to the given fourth powers, are exactly the 2^10-element level-4 coset.
Nothing is gained: the pair-product system is the same quartic problem rewritten.
""" % (126 * 125 // 2, 126 * 125 // 2, (126 * 125 // 2) * 2))

# ---------------------------------------------------------------- (D) obstruction
print("== (D) exact obstruction ==")
print(""" 1. The relations are homogeneous of degree 4 in Q and bilinear in Z: they are equations
    'linear form in Z  times  linear form in Z  =  ...'.  Only the degenerate family
    (i',j')=(i,j) cancels a factor and gives a linear equation; that subsystem has at most
    %d independent equations (measured) in 65536 unknowns Z and leaves >= %d dimensions.
 2. The known data (the 126 fourth powers) fix only the DIAGONAL of the symmetric square,
    Z_aa^2 = theta_a^4, and even that only up to the global c^2: they never give a linear
    condition on Z.
 3. The only way to select the 1024 genuine rank-1 solutions among the linear solution space is
    the Pluecker/rank-1 condition, which is quadratic -- i.e. exactly as hard as the original
    phase problem.  Any 'linearisation' of a quadratic system in N=32896 variables needs
    N(N+1)/2 = %.2e auxiliaries, far beyond feasibility.
 4. Measured experimentally (q1_phases.py): coordinate descent / annealing on the quartic system
    does not approach the solution set at all (stalls at ~2/3 violated instances).""" % (edges, 65536 - edges, 32896 * 32897 / 2))
