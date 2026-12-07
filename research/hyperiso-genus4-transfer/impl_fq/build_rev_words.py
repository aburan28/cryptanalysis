# Build the CORRECT word table.  The step for word [g1,...,gn] applies the structure changes left to right
# (array V_w = g_n(...g_1(V0)), modular matrix gamma_w = gamma_{g_n}...gamma_{g_1}) and quotients by the
# points whose gamma_w-structure characteristic is standard: old char = gamma_w^T (a;0).  Since each
# generator's index rule is psi_g = gamma_g^T ("new index -> old index"), the composed rule is
# psi_w = psi_{g1} o ... o psi_{gn}, i.e. the kernel is the fold of the Lagrangian action in REVERSE letter
# order -- whereas the BFS recorded the forward fold.  Hence: applying the pipeline with the REVERSED word
# rev(w) = [g_n,...,g_1] quotients exactly by the Lagrangian the dict attributes to w.
import pickle, numpy as np, sys, itertools as it
sys.path.insert(0, "core"); import theta_maps as T
def bits(j): return [(j >> k) & 1 for k in range(4)]
def digs(k4): return [(k4 // (4 ** k)) % 4 for k in range(4)]
def codeb(b): return sum((b[k] & 1) * 4 ** k for k in range(4))
def gen_S():
    Pm = np.zeros(4096, dtype=np.int64); E = np.zeros(4096, dtype=np.int64)
    for alp in range(16):
        av = bits(alp); bprp_row = sum(av[k] << k for k in range(4))
        for bp in range(256):
            d = digs(bp); bpr = T.bpr_of(bp)
            Pm[alp * 256 + bp] = bpr * 256 + codeb(av)
            E[alp * 256 + bp] = (2 * sum(av[k] * d[k] for k in range(4)) + 4 * T.dot_parity(alp, bpr)) % 8
    return Pm, E
def gen_T(B):
    Pm = np.zeros(4096, dtype=np.int64); E = np.zeros(4096, dtype=np.int64)
    for alp in range(16):
        av = bits(alp); Ba = [sum(B[i][j] * av[j] for j in range(4)) for i in range(4)]
        e = (-sum(av[i] * Ba[i] for i in range(4)) - 2 * sum(av[i] * B[i][i] for i in range(4))) % 8
        for bp in range(256):
            d = digs(bp); b0 = sum(((d[k] + Ba[k] + B[k][k]) % 4) * 4 ** k for k in range(4))
            Pm[alp * 256 + bp] = alp * 256 + b0; E[alp * 256 + bp] = e
    return Pm, E
def gen_D(L):
    Li = np.array([[int(round(x)) for x in row] for row in np.linalg.inv(np.array(L, dtype=float))], dtype=np.int64)
    Pm = np.zeros(4096, dtype=np.int64); E = np.zeros(4096, dtype=np.int64)
    for alp in range(16):
        av = bits(alp); aln = sum((sum(L[k][i] * av[k] for k in range(4)) % 2) << i for i in range(4))
        for bp in range(256):
            d = digs(bp); b0 = sum((int(sum(Li[i][k] * d[k] for k in range(4))) % 4) * 4 ** i for i in range(4))
            Pm[alp * 256 + bp] = aln * 256 + b0
    return Pm, E
def Emat_of(i, j): return [[1 if (r == i and c == j) else 0 for c in range(4)] for r in range(4)]
GEN = {"S": gen_S()}
for i in range(4): GEN["T_%d%d" % (i, i)] = gen_T(Emat_of(i, i))
for i in range(4):
    for j in range(i + 1, 4):
        B = [[Emat_of(i, j)[r][c] + Emat_of(j, i)[r][c] for c in range(4)] for r in range(4)]; GEN["T_%d%d" % (i, j)] = gen_T(B)
        Ls = [[1 if (r == c and r not in (i, j)) else (1 if (r == i and c == j) or (r == j and c == i) else 0) for c in range(4)] for r in range(4)]
        Lh = [[1 if r == c else (1 if (r == i and c == j) else 0) for c in range(4)] for r in range(4)]
        GEN["Dswap%d%d" % (i, j)] = gen_D(Ls); GEN["Dshear%d%d" % (i, j)] = gen_D(Lh)
def compose(P, E, Pg, Eg): return P[Pg], (Eg + E[Pg]) % 8
OLD = pickle.load(open("lagrangian_words_py.pkl", "rb"))
# sanity: recomposing the FORWARD words reproduces the stored (P,E)
chk = 0
for key, (w, Pw, Ew) in list(OLD.items())[:200]:
    P = np.arange(4096); E = np.zeros(4096, dtype=np.int64)
    for g in w: P, E = compose(P, E, *GEN[g])
    chk += int((np.array_equal(P, Pw) and np.array_equal(E, Ew)))
print("forward recomposition reproduces stored (P,E) for %d of 200 words" % chk)
NEW = {}
for key, (w, Pw, Ew) in OLD.items():
    rw = list(reversed(w)); P = np.arange(4096, dtype=np.int64); E = np.zeros(4096, dtype=np.int64)
    for g in rw: P, E = compose(P, E, *GEN[g])
    NEW[key] = (rw, P, E)
print("words whose reversed word equals the original: %d of %d" % (sum(1 for k, (w, P, E) in OLD.items() if list(w) == list(reversed(w))), len(OLD)))
pickle.dump(NEW, open("lagrangian_words_rev.pkl", "wb"))
print("saved lagrangian_words_rev.pkl: key -> (reversed word, P, E); the step with these quotients by the tracked Lagrangian")
