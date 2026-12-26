# Correct LINEAR dictionary  characteristic (alpha;beta)  ->  2-torsion point, and kernel types.
#
# Geometry. 2-torsion points of Jac(H) are z_T = sum_{i in T}[W_i - inf] for subsets T of the 10
# Weierstrass points modulo complement:  {0} U {pairs} (45) U {4-subsets} (210).  Weil pairing
# e2(z_T, z_T') = (-1)^{|T cap T'|}.  A (2,2,2,2)-kernel is a 4-dimensional isotropic subspace.
# Thomae pairs the 126 NON-vanishing even theta constants c with 4-subsets S of the 9 finite
# points: theta[c](0)^4 = zeta * W_S.  S labels the theta CHARACTERISTIC L_S = z_S + 3inf, while
# the half-period of c is z_c = z_S + z_{K0} with K0 the Riemann-constant subset; K0 is the partition
# paired with the ZERO characteristic (theta(0) != 0 for an indecomposable Jacobian).  Hence
#     c  ->  z_c = e_{S(c)} + e_{K0}   must be LINEAR in c.
# Validation: (i) the 126 pairs satisfy it (up to the 4 magnitude ties), (ii) every one of the 2295
# Lagrangians becomes isotropic (a wrong offset would break this), (iii) 0 -> 0.
import json, pickle, itertools as it, sys
from collections import Counter

def enc_ab(al, be): return tuple([(al >> k) & 1 for k in range(4)] + [(be >> k) & 1 for k in range(4)])
def rref(rows):
    M = [list(r) for r in rows]; n = len(M[0]); piv = []; r0 = 0
    for c in range(n):
        p = next((r for r in range(r0, len(M)) if M[r][c]), None)
        if p is None: continue
        M[r0], M[p] = M[p], M[r0]
        for r in range(len(M)):
            if r != r0 and M[r][c]: M[r] = [(M[r][k] + M[r0][k]) % 2 for k in range(n)]
        piv.append(c); r0 += 1
    return M[:r0], piv

def fit_linear(pairs, K0):
    """Incremental F2 fit of N (8x9) with c.N = e_S + e_K0.  Returns (N, violating pair indices).
    Consistency is a property of the augmented system [rowsA | rhs]; rows are accepted greedily."""
    rhs = [[1 if (j in S) != (j in K0) else 0 for j in range(9)] for (c, S, z) in pairs]
    rowsA = [list(enc_ab(c[0], c[1])) for (c, S, z) in pairs]
    # RREF of the augmented matrix [rowsA | rhs] over the accepted rows (8 + 9 columns)
    R = []; piv = []
    def reduce(vec):
        v = list(vec)
        for i, c in enumerate(piv):
            if v[c]: v = [(v[k] + R[i][k]) % 2 for k in range(len(v))]
        return v
    accepted = []
    for i in range(len(pairs)):
        v = reduce(rowsA[i] + rhs[i])
        if all(x == 0 for x in v): continue                     # dependent & consistent
        if all(x == 0 for x in v[:8]):                         # dependent & INCONSISTENT
            continue
        c = next(k for k in range(17) if v[k]); piv.append(c); R.append(v); accepted.append(i)
    # extract N: solve the 8x8 system (rowsA has rank 8 over the accepted set)
    Ncols = []
    if len(piv) < 8: return None, None
    # back-substitution: we need N with rowsA.N = rhs for accepted rows; use rref on [rowsA|rhs] restricted to cols 0..8 per rhs column
    sub = [rowsA[i] for i in accepted]; subr = [rhs[i] for i in accepted]
    for j in range(9):
        aug = [sub[i] + [subr[i][j]] for i in range(len(sub))]
        Rj, pivj = rref(aug)
        if len(Rj) < 8: return None, None
        col = [0] * 8
        for i2, c in enumerate(pivj): col[c] = Rj[i2][8]
        Ncols.append(col)
    N = [[Ncols[j][r] for j in range(9)] for r in range(8)]
    bad = [i for i, (c, S, z) in enumerate(pairs)
           if tuple(sum(rowsA[i][r] * N[r][j] for r in range(8)) % 2 for j in range(9)) != tuple(rhs[i])]
    return N, bad

def apply_N(N, c):
    v = enc_ab(c[0], c[1]); return tuple(sum(v[r] * N[r][j] for r in range(8)) % 2 for j in range(9))

def canon10(T):
    """even-weight 9-vector -> canonical subset of the 10 points {0..8} U {9 = inf} of size <= 4."""
    S = frozenset(j for j in range(9) if T[j])
    return S if len(S) <= 4 else frozenset(j for j in range(10) if (j == 9 or not T[j]))

def sp(T, U): return sum(t * u for t, u in zip(T, U)) % 2          # log of the Weil pairing (even-weight reps)

WORDS = pickle.load(open("lagrangian_words_py.pkl", "rb"))
by_word = {" ".join(w): key for key, (w, P, E) in WORDS.items()}
def lag_vectors(key):
    basis = [list(b) for b in key]; out = set()
    for coef in it.product((0, 1), repeat=4):
        out.add(tuple(sum(coef[i] * basis[i][k] for i in range(4)) % 2 for k in range(8)))
    return sorted(out)

def read_census(f):
    good, zero = [], []
    for line in open(f):
        parts = line.rstrip("\n").split("\t")
        if parts[0] == "J0": good.append(parts[2].strip())
        elif parts[0] == "ZEROANCHOR": zero.append(parts[1].strip())
    return good, zero

CURVES = {"c1": ("../impl_m3/transport_pairs.json", "census_59.txt"),
          "c2": ("../impl_m3/transport_pairs_b.json", "census2_59.txt"),
          "c3": ("../impl_m3/transport_pairs_c.json", "census3_59.txt")}
PHI = {}; GOOD = {}; ZERO = {}; TYPES = {}; GRP = {}
for name, (pf, cf) in CURVES.items():
    pairs = json.load(open(pf))["pairs"]
    K0 = next(S for (c, S, z) in pairs if c == [0, 0])
    N, bad = fit_linear(pairs, K0)
    if N is None: print(name, 'NO LINEAR DICTIONARY'); sys.exit(1)
    PHI[name] = N; GOOD[name], ZERO[name] = read_census(cf)
    print("== %s: K0 = %s ; linear dictionary found ; %d of 126 pairs violate it: %s" % (name, sorted(K0), len(bad), [(pairs[i][0], pairs[i][1]) for i in bad]))
    print("   0 -> %s ; even-weight images: %s" % (apply_N(N, [0, 0]), all(sum(apply_N(N, [al, be])) % 2 == 0 for al in range(16) for be in range(16))))
    # isotropy over all 2295 Lagrangians
    iso = 0; types = Counter(); grp = {}
    for key in WORDS:
        els = [apply_N(N, (sum(v[k] << k for k in range(4)), sum(v[4 + k] << k for k in range(4)))) for v in lag_vectors(key)]
        if all(sp(x, y) == 0 for x, y in it.combinations(els, 2)): iso += 1
        pts = [canon10(T) for T in els]
        t = (sum(1 for p in pts if len(p) == 2), sum(1 for p in pts if len(p) == 4))
        types[t] += 1; grp[key] = frozenset(pts)
    print("   isotropic Lagrangians: %d of 2295" % iso)
    TYPES[name] = types; GRP[name] = grp
print("\nnumber of pairs (p) -> count of Lagrangians, per curve's dictionary:")
for name in CURVES: print("  ", name, dict(sorted(TYPES[name].items())))
pts0 = GRP["c1"][by_word[""]]
print("\nstandard kernel (c1) as 10-point subsets:", sorted((sorted(p) for p in pts0), key=lambda p: (len(p), p)))
for name in CURVES:
    print("\n== %s: GOOD kernels (as 10-point subgroups)" % name)
    tc = Counter()
    for w in GOOD[name]:
        pts = GRP[name][by_word[w]]; t = (sum(1 for p in pts if len(p) == 2), sum(1 for p in pts if len(p) == 4)); tc[t] += 1
        print("   %-42s pairs=%d quads=%d  pairs: %s" % (w, t[0], t[1], sorted(tuple(sorted(p)) for p in pts if len(p) == 2)))
    print("   good by type:", dict(sorted(tc.items())))
G1 = {GRP["c1"][by_word[w]] for w in GOOD["c1"]}; G2 = {GRP["c2"][by_word[w]] for w in GOOD["c2"]}; G3 = {GRP["c3"][by_word[w]] for w in GOOD["c3"]}
print("\n|G1|=%d |G2|=%d |G3|=%d ; G2==G3: %s ; |G1 & G2| = %d" % (len(G1), len(G2), len(G3), G2 == G3, len(G1 & G2)))
same = sum(1 for k in WORDS if GRP["c1"][k] == GRP["c2"][k]); print("words with the same 10-point subgroup in c1 and c2: %d of 2295" % same)
pickle.dump({"PHI": PHI, "GRP": GRP, "GOOD": GOOD, "ZERO": ZERO}, open("kernel_types2.pkl", "wb"))
