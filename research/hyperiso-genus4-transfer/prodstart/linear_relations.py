"""linear_relations.py -- the LINEAR subsystems of the quartic relations, and why they are weak.

The C-R relation for (i,j,k,l,m,chi):
    S(i,j) S(k,l) = S(i',j') S(k',l'),  S(u,v) = sum_{t in {0,2}^4} chi(t) Q[u+t]Q[v+t],
is QUADRATIC in Z[a][b] = Q[a]Q[b].  It becomes linear in Z only if one factor repeats:
    (i',j') = (i,j)  <=>  m = 2i = 2j  (i,j the same bpr).
The resulting relation is  S(k,l) = S(2i-k, 2i-l)  for k+l = -(i+j) mod 4 (valid when S(i,j)!=0).
This script computes the orbits of S-positions (k,l) under all such relations and hence the
exact nullity of that linear system in the 65536-dim space of Z (65536 x 16 S-values is a
bijective linear image of Z, so the solution space has dimension 16 * #orbits).
Also verifies the relation on the true state (sampled).
"""
import sys, os, json, pickle, random

sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import field, theta_maps as T, riemann as R

P = int(sys.argv[1]) if len(sys.argv) > 1 else 19
F = field.Fq2Field(P)
tr = pickle.load(open("/Volumes/SSD990/llm/tmp/opencode/hyperiso/prodstart/truths_p%d.pkl" % P, "rb"))
Q = tr["Q"]
add4, sub4 = T.add4, R.sub4

# ---------------------------------------------------------------- union-find on S-positions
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

pairs_ij = set()
for i in range(256):
    bi = T.bpr_of(i)
    for j in range(256):
        if T.bpr_of(j) != bi:
            continue
        if add4(i, i) != add4(j, j):
            continue
        pairs_ij.add((add4(i, i), add4(i, j)))
print("distinct (m=2i, w=i+j) families:", len(pairs_ij))
edges = 0
for (m, w) in pairs_ij:
    for k in range(256):
        l = sub4(0, add4(w, k))
        kp, lp = sub4(m, k), sub4(m, l)
        edges += union(k * 256 + l, kp * 256 + lp)
comps = {}
for x in range(65536):
    comps.setdefault(find(x), []).append(x)
print("edges added: %d ;  orbits of S-positions: %d" % (edges, len(comps)))
# pair-sum (k+l) is preserved by each relation up to +/-, so orbits never mix pair-sums
sums = set()
for rt, vals in comps.items():
    sums.add(vals[0] // 256 + vals[0] % 256)     # just informational (mod-4 sum not enforced here)
print("largest orbits:", sorted((len(v) for v in comps.values()), reverse=True)[:10])
print("At most %d independent LINEAR conditions on the %d values Z[a][b];"
      " nullity >= %d" % (edges, 65536, 65536 - edges))

# ---------------------------------------------------------------- sampled verification
print("\nverifying S(k,l) == S(2i-k,2i-l) on the true state (sampled, all chi):")
rng = random.Random(0)
fams = sorted(pairs_ij)
ok = bad = 0
for _ in range(3000):
    m, w = rng.choice(fams)
    k = rng.randrange(256)
    l = sub4(0, add4(w, k))
    chi = rng.randrange(16)
    # need some i with 2i = m and some j with 2j = m and i+j = w, S(i,j,chi) != 0
    found = None
    for i in range(256):
        if add4(i, i) != m:
            continue
        j = sub4(w, i)
        if add4(j, j) != m:
            continue
        s = R.S_chi(Q, i, j, chi)
        if s != F.zero:
            found = (i, j, s)
            break
    if found is None:
        continue
    lhs = R.S_chi(Q, k, l, chi)
    rhs = R.S_chi(Q, sub4(m, k), sub4(m, l), chi)
    if lhs == rhs:
        ok += 1
    else:
        bad += 1
print("  %d ok, %d violations" % (ok, bad))

# ---------------------------------------------------------------- dimension bookkeeping
print("""
INTERPRETATION (the obstruction, part 1)
  * A relation is homogeneous of degree 4 in Q, i.e. QUADRATIC in Z = Q Q^T.  There is no
    relation that is linear in Z: the cancellation (i',j')=(i,j) that would give one produces
    only the pair-sum-reflected identities above, giving at most %d independent linear
    conditions in the 65536-dimensional space of Z -- leaving >= %d dimensions.
  * The known data are Z[a][a]^2 = theta_a^4 (the diagonal only), a condition on the
    SYMMETRIC SQUARE of Z, not on Z.  Total: the linear data cannot pin Z.""" % (edges, 65536 - edges))
