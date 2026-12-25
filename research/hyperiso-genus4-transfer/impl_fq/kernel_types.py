# Structure of the good kernels as 2-torsion POINTS. For each kernel element c=(alpha;beta) (Sage
# structure): partition S4 = A.c + t0 (affine model from the magnitude pairing); dictionary
# characteristic (x;y) = elt^{-1}(S4 ^ U); 2-torsion point = sum_k x_k q_k + sum_k y_k p_k with
# q_k = [W_{2k-1}-W_{2k}] <-> {2k-1,2k}, p_k = [W_1+..+W_{2k-1} - (2k-1)inf] <-> {1..2k-1}.
import json, pickle, itertools as it, numpy as np, sys
sys.path.insert(0, "core")
import thomae as TH
PAIRS = {"c1": "../impl_m3/transport_pairs.json", "c2": "../impl_m3/transport_pairs_b.json", "c3": "../impl_m3/transport_pairs_c.json"}
GOOD = {"c1": census_59_words, "c2": census2_59_words, "c3": census3_59_words} if False else None
def load_words(f):
    ws = []
    for line in open(f):
        if line.startswith("J0"): ws.append(line.split("\t")[2].strip().split(" "))
    return ws
def enc_ab(al, be): return tuple([(al>>k)&1 for k in range(4)] + [(be>>k)&1 for k in range(4)])
def vec_T(T4):
    v = [0]*9
    for i in T4: v[i] = 1
    return tuple(v)
def solve_f2(M, y):
    M = [list(r)+[y[i]] for i, r in enumerate(M)]; n = len(M[0])-1; piv = []; r0 = 0
    for c in range(n):
        p = next((r for r in range(r0, len(M)) if M[r][c]), None)
        if p is None: continue
        M[r0], M[p] = M[p], M[r0]
        for r in range(len(M)):
            if r != r0 and M[r][c]: M[r] = [(M[r][k]+M[r0][k])%2 for k in range(n+1)]
        piv.append(c); r0 += 1
    for r in range(r0, len(M)):
        if M[r][n]: return None
    x = [0]*n
    for i, c in enumerate(piv): x[c] = M[i][n]
    return x
def affine_model(pairs, datafile):
    d = json.load(open(datafile)); a_br = d["a"]
    def Vs(S):
        r = 1
        for i in range(len(S)):
            for j in range(i+1, len(S)): r *= (S[i]-S[j])
        return r
    def W_of(S4):
        Tt = [k for k in range(9) if k not in S4]; return abs(Vs([a_br[i] for i in S4])*Vs([a_br[i] for i in Tt]))
    wv = [W_of(tuple(S)) for (c, S, z) in pairs]
    from collections import Counter
    cw = Counter(wv)
    uniq = [(c, S, z) for (c, S, z), w in zip(pairs, wv) if cw[w] == 1]
    rows = [(enc_ab(c[0], c[1]), vec_T(tuple(S))) for (c, S, z) in uniq]
    (c0, T0) = rows[0]; Acols = []
    for j in range(9):
        sol = solve_f2([[(a^b) for (a,b) in zip(c0,c)] for (c,T) in rows], [((T0[j]+T[j])%2) for (c,T) in rows])
        Acols.append(sol)
    def T_of(al, be):
        c = enc_ab(al, be); out = []
        for j in range(9):
            s = T0[j]
            for k in range(8):
                if (c0[k]^c[k]) and Acols[j][k]: s ^= 1
            out.append(s)
        return tuple(out)
    return T_of
# dictionary: elt(m) for m in (Z/2)^8 -> even subset (frozenset); invert
ELT = {m: TH.elt(m) for m in range(256)}
INV = {v: k for k, v in ELT.items()}
U = TH.U
def point_subset(al, be, T_of):
    S4 = frozenset(i+1 for i in range(9) if T_of(al, be)[i])      # partition (4 finite points)
    Sdict = (S4 | {'inf'}) ^ U                                       # elt(x;y) = (T_fin + inf) ^ U
    m = INV.get(frozenset(Sdict))
    if m is None: return None
    x = [(m>>k)&1 for k in range(4)]; y = [(m>>(4+k))&1 for k in range(4)]
    T = set()
    for k in range(4):
        if x[k]: T ^= {2*k+1, 2*k+2}
        if y[k]: T ^= set(range(1, 2*k+1))
    return tuple(sorted(T))
WORDS = pickle.load(open("lagrangian_words_py.pkl","rb"))
by_word = {" ".join(w): key for key, (w, P, E) in WORDS.items()}
def lag_elems(key):
    basis = [np.array(b) for b in key]; els = set()
    for coef in it.product((0,1), repeat=4):
        v = tuple(int(sum(coef[i]*basis[i][k] for i in range(4))%2) for k in range(8)); els.add(v)
    return sorted(els)
DATA = {"c1": "../impl_m3/g4_data.json", "c2": "../impl_m3/g4b_data.json", "c3": "../impl_m3/g4c_data.json"}
for name, pf, cf in (("c1", PAIRS["c1"], "census_59.txt"), ("c2", PAIRS["c2"], "census2_59.txt"), ("c3", PAIRS["c3"], "census3_59.txt")):
    pairs = json.load(open(pf))["pairs"]; T_of = affine_model(pairs, DATA[name])
    good = load_words(cf)
    print("=== curve %s: %d good kernels" % (name, len(good)))
    from collections import Counter
    summary = Counter()
    for w in good:
        key = by_word[" ".join(w)]; els = lag_elems(key)
        pts = [point_subset(sum(e[k]<<k for k in range(4)), sum(e[4+k]<<k for k in range(4)), T_of) for e in els]
        pts = [p for p in pts if p is not None]
        sizes = Counter(len(p) for p in pts)
        pairsn = sum(1 for p in pts if len(p) == 2)
        gen4 = all(len(p) in (2,) for p in pts[1:5])
        summary[(tuple(sorted(sizes.items())), pairsn)] += 1
        if name != "c1" or len(good) <= 12:
            print("  '%s': element sizes %s, pair-elements %d, example pts %s" % (" ".join(w), dict(sorted(sizes.items())), pairsn, pts[:6]))
    print("  summary (sizes, #pairs) -> count:", dict(summary))
