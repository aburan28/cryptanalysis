# Independent check of WHICH kernel the step for a word quotients by (no structure changes used on the
# reference side).  Over C, on curve 1's period matrix tau.
#  Candidates for word [g1..gn] (gamma_w = gamma_{gn}...gamma_{g1} = ((A,B),(C,D))):
#     K_R   = gamma_w^T (a;0) = {(Aa; Ba)}              (reversed fold = the corrected convention)
#     K_fwd = (gamma_{g1}...gamma_{gn})^T (a;0)        (forward fold = what the BFS recorded)
#  Reference: the quotient torus C^4/Lambda', Lambda' = {(tau u + v)/2 : (u;v) in L}, L = 2Z^8 + {(Aa;Ba)},
#  with the principal form E'((u;v),(u';v')) = u.v' - v.u'.  Symplectic reduction of (L,E') -> period matrix
#  tau'; theta constants by series -> multiset of |theta_m| over the 136 even characteristics (a ppav invariant).
#  Pipeline: lifted start -> (P_w,E_w) structure change -> (DUP)/(M) -> |V'| (anchor-sign free).
import json, pickle, itertools as it, numpy as np, sys, cmath
sys.path.insert(0, "core"); import theta_maps as T
d = json.load(open("../impl_m3/g4_data.json"))
tau = np.array([[complex(s.replace(" ", "").replace("+-", "-")) for s in row] for row in d["omega"]])
g = 4; I4 = np.eye(4, dtype=np.int64)
def block(M): return np.array(M, dtype=np.int64)
def mats():
    M = {"S": block([[0]*4 + [-1 if i == j else 0 for j in range(4)] for i in range(4)] + [[1 if i == j else 0 for j in range(4)] + [0]*4 for i in range(4)])}
    E = lambda i, j: [[1 if (r == i and c == j) else 0 for c in range(4)] for r in range(4)]
    for i in range(4):
        B = E(i, i); M["T_%d%d" % (i, i)] = block([[int(i_ == j_) + B[i_][j_ - 4] if j_ >= 4 else int(i_ == j_) for j_ in range(8)] for i_ in range(4)] + [[int(i_ == j_) for j_ in range(8)] for i_ in range(4, 8)])
    for i in range(4):
        for j in range(i + 1, 4):
            B = [[E(i, j)[r][c] + E(j, i)[r][c] for c in range(4)] for r in range(4)]
            M["T_%d%d" % (i, j)] = block([[int(i_ == j_) + B[i_][j_ - 4] if j_ >= 4 else int(i_ == j_) for j_ in range(8)] for i_ in range(4)] + [[int(i_ == j_) for j_ in range(8)] for i_ in range(4, 8)])
            Ls = [[1 if (r == c and r not in (i, j)) else (1 if (r == i and c == j) or (r == j and c == i) else 0) for c in range(4)] for r in range(4)]
            Lh = [[1 if r == c else (1 if (r == i and c == j) else 0) for c in range(4)] for r in range(4)]
            for nm, L in (("Dswap%d%d" % (i, j), Ls), ("Dshear%d%d" % (i, j), Lh)):
                Li = np.array([[int(round(x)) for x in row] for row in np.linalg.inv(np.array(L, dtype=float))], dtype=np.int64)
                G = np.zeros((8, 8), dtype=np.int64); G[:4, :4] = np.array(L); G[4:, 4:] = Li.T       # gamma = ((L,0),(0,L^-T)): gamma tau = L tau L^T
                M[nm] = G
    return M
GM = mats()
# check psi_g = gamma_g^T against the dict's act functions for the generators (characteristic level)
def act_S(m): return (tuple(m[4:]), tuple(m[:4]))
def act_T(B): return lambda m: (tuple(m[:4]), tuple((m[4+k] + sum(B[k][j]*m[j] for j in range(4))) % 2 for k in range(4)))
def act_D(L):
    Li = np.array([[int(round(x)) for x in row] for row in np.linalg.inv(np.array(L, dtype=float))], dtype=np.int64)
    return lambda m: (tuple(int(sum(L[k][r]*m[k] for k in range(4))) % 2 for r in range(4)), tuple(int(sum(Li[r][k]*m[4+k] for k in range(4))) % 2 for r in range(4)))
def E_(i, j): return [[1 if (r == i and c == j) else 0 for c in range(4)] for r in range(4)]
okc = 0
for name, G in GM.items():
    Gt = (G.T) % 2
    for m in it.product((0, 1), repeat=8):
        mv = np.array(m); img = tuple(int(x) for x in (Gt @ mv) % 2)
        if name == "S": ref = act_S(m)
        elif name.startswith("T"):
            i, j = int(name[2]), int(name[3]); B = [[E_(i, j)[r][c] + E_(j, i)[r][c] for c in range(4)] for r in range(4)] if i != j else E_(i, i); ref = act_T(B)(m)
        else:
            i, j = int(name[-2]), int(name[-1])
            L = [[1 if (r == c and r not in (i, j)) else (1 if (r == i and c == j) or (r == j and c == i) else 0) for c in range(4)] for r in range(4)] if name.startswith("Dswap") else [[1 if r == c else (1 if (r == i and c == j) else 0) for c in range(4)] for r in range(4)]
            ref = act_D(L)(m)
        ref = tuple(ref[0]) + tuple(ref[1]); okc += int(img == ref)
print("gamma_g^T == act_g on all characteristics, all generators: %d of %d" % (okc, 23 * 256))
def gamma_of(word):
    G = np.eye(8, dtype=np.int64)
    for ltr in word: G = GM[ltr] @ G          # gamma_w = gamma_{gn} ... gamma_{g1}
    return G
# ---------- symplectic reduction of (L, E') ----------
J = np.block([[np.zeros((4, 4), dtype=np.int64), np.eye(4, dtype=np.int64)], [-np.eye(4, dtype=np.int64), np.zeros((4, 4), dtype=np.int64)]])
def hnf_rows(G):
    """row-style HNF basis (integer) of the lattice spanned by the rows of G."""
    M = [list(map(int, r)) for r in G]; n = len(M[0]); r0 = 0; pivots = []
    for c in range(n):
        while True:
            nz = [r for r in range(r0, len(M)) if M[r][c] != 0]
            if len(nz) <= 1: break
            nz.sort(key=lambda r: abs(M[r][c])); p = nz[0]
            for r in nz[1:]:
                q = M[r][c] // M[p][c]; M[r] = [(M[r][k] - q * M[p][k]) for k in range(n)]
        nz = [r for r in range(r0, len(M)) if M[r][c] != 0]
        if not nz: continue
        p = nz[0]; M[r0], M[p] = M[p], M[r0]
        if M[r0][c] < 0: M[r0] = [-x for x in M[r0]]
        r0 += 1; pivots.append(c)
        if r0 == n: break
    return [M[r] for r in range(r0)]
def symplectic_basis(G):
    """G: integer Gram matrix (8x8) of the Riemann form on a lattice basis. Return integer rows
    (coefficients in that basis) (u1..u4, v1..v4) with Gram = J."""
    B = [list(e) for e in np.eye(8, dtype=np.int64)]; assert len(B) == 8
    def E(a, b): return int(round(np.array(a) @ G @ np.array(b)))
    out_a, out_b = [], []
    for step in range(4):
        found = None
        for i in range(len(B)):
            for j in range(len(B)):
                if i != j and abs(E(B[i], B[j])) == 1: found = (i, j); break
            if found: break
        assert found, "not unimodular"
        i, j = found; a, b = B[i], B[j]
        if E(a, b) == -1: b = [-x for x in b]
        rest = [B[k] for k in range(len(B)) if k not in (i, j)]
        new = []
        for r in rest:
            ea, eb = E(r, a), E(r, b)
            r2 = [r[k] - eb * a[k] + ea * b[k] for k in range(8)]
            assert E(r2, a) == 0 and E(r2, b) == 0; new.append(r2)
        out_a.append(a); out_b.append(b); B = new
    return out_a, out_b
ImI = np.linalg.inv(tau.imag)
def Eform(z, w): return 2.0 * float(np.imag(np.conj(z) @ ImI @ w))
def quotient_period(Kvecs):
    """Kvecs: 4 integer 8-vectors (u_i; v_i) = (A e_i; B e_i): half-periods (tau u + v)/2."""
    G = [list(2 * e) for e in np.eye(8, dtype=np.int64)] + [list(map(int, k)) for k in Kvecs]
    L = hnf_rows(G); assert len(L) == 8
    Z = [ (tau @ np.array(r[:4]) + np.array(r[4:])) / 2 for r in L ]
    Gm = np.array([[Eform(z, w) for w in Z] for z in Z])
    if np.abs(Gm - np.round(Gm)).max() > 1e-7: return None, Gm            # form not integral: K not isotropic
    Gm = np.round(Gm).astype(np.int64)
    A, Bv = symplectic_basis(Gm)
    Za = np.array([sum(c * z for c, z in zip(a, Z)) for a in A]).T
    Zb = np.array([sum(c * z for c, z in zip(b, Z)) for b in Bv]).T
    tp = np.linalg.solve(Za, Zb)
    if np.linalg.eigvalsh(tp.imag)[0] < 0: tp = -tp
    return tp, Gm
def theta_consts(tp, N):
    grid = np.array(list(it.product(range(-N, N + 1), repeat=4)), float)
    Q = np.einsum('ni,ij,nj->n', grid, tp, grid)
    out = {}
    for al in range(16):
        av = np.array([(al >> i) & 1 for i in range(4)], float) / 2
        q = Q + 2 * (grid @ (tp @ av)) + av @ (tp @ av)
        for be in range(16):
            if bin(al & be).count('1') % 2: continue
            bv = np.array([(be >> i) & 1 for i in range(4)], float) / 2
            out[(al, be)] = np.sum(np.exp(1j * np.pi * q) * np.exp(2j * np.pi * (grid @ bv + av @ bv)))
    return out
def mags(vals):
    v = np.array([abs(x) for x in vals]); v = v / v.max(); return np.sort(v)
def compare(m1, m2): return float(np.abs(m1 - m2).max())
# ---------- pipeline side (complex), magnitudes only ----------
WORDS = pickle.load(open("lagrangian_words_py.pkl", "rb")); by_word = {" ".join(w): key for key, (w, P, E) in WORDS.items()}
tc = theta_consts(tau, 14)
V16 = [[tc[(al, be)] / tc[(0, 0)] if (al + be) * 0 == 0 and bin(al & be).count('1') % 2 == 0 else 0 for be in range(16)] for al in range(16)]
z8 = lambda e: cmath.exp(2j * np.pi * (e % 8) / 8)
def lift(V):
    out = [[None] * 256 for _ in range(16)]
    for al in range(16):
        for k4 in range(256):
            bpr, kdiv = T.bpr_of(k4), T.kdiv_of(k4)
            out[al][k4] = V[al][bpr] if not T.dot_parity(al, kdiv) else -V[al][bpr]
    return out
def pipeline_mags(word):
    key = by_word[word]; w, Pw, Ew = WORDS[key]
    V = lift(V16); flat = [V[i // 256][i % 256] for i in range(4096)]
    Vg = [[z8(int(Ew[i * 256 + j])) * flat[int(Pw[i * 256 + j])] for j in range(256)] for i in range(16)]
    a = [Vg[al][0] for al in range(16)]
    D = [sum(a[e] * a[al ^ e] for e in range(16)) for al in range(16)]
    k4b = [T.k4_of(bp, 0) for bp in range(16)]
    out = []
    for al in range(16):
        for bp in range(16):
            if T.parity(al, bp) == 0:
                Mv = sum(Vg[al ^ e][k4b[bp]] * Vg[e][k4b[bp]] for e in range(16))
                out.append(abs(Mv) / np.sqrt(abs(D[al]) / abs(D[0])))
    v = np.array(out); v = v / v.max(); return np.sort(v), D
tests = [("T_22 T_02 Dshear12"), ("T_11 T_22 T_33 T_03"), ("T_11 T_22 T_01 T_13 T_23"), ("T_00 T_03"), ("S"), ("T_00 T_01 S Dshear02 Dshear03"), ("T_00 T_12 S T_02 Dshear23"), ("T_33 T_23 Dshear03 T_13 Dshear13"), ("Dshear23 Dshear03 T_22 S T_22 T_11 T_00"), ("T_02 Dshear12 T_03 T_22 T_00"), ("T_22 T_02"), ("T_11 T_03 T_12 T_13")]
for word in tests:
    G = gamma_of(word.split(" ")); Gt = G.T; A, B = Gt[:4, :4], Gt[:4, 4:]        # K_R = gamma_w^T(a;0) = {(A^T a; B^T a)} with (A,B) the blocks of gamma_w^T
    Gf = np.eye(8, dtype=np.int64)
    for ltr in reversed(word.split(" ")): Gf = GM[ltr] @ Gf       # gamma_{g1}...gamma_{gn}
    KR = [np.concatenate([Gt[:4, i], Gt[4:, i]]) for i in range(4)]
    Gf2 = Gf.T; KF = [np.concatenate([Gf2[:4, i], Gf2[4:, i]]) for i in range(4)]   # column i of gamma^T
    same = all((KR[i] % 2 == KF[i] % 2).all() for i in range(4))
    pm, D = pipeline_mags(word)
    tR, Gm = quotient_period(KR); assert tR is not None, 'K_R not isotropic'; mR = mags(theta_consts(tR, 10).values())
    if same: mF = mR
    else:
        tF, _ = quotient_period(KF); assert tF is not None, 'K_fwd not isotropic'; mF = mags(theta_consts(tF, 10).values())
    print("%-36s K_R == K_fwd: %-5s | pipeline vs quotient by K_R: %.2e | vs K_fwd: %.2e | Im tau' pos: %s" % (word, same, compare(pm, mR), compare(pm, mF), bool(np.linalg.eigvalsh(tR.imag)[0] > 0)))
