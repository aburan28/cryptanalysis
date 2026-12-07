# RANDOM (2,2,2,2)-WALK over F_{19^2}, fixed field. Pure python3 + numpy + the core.
# Per state: enumerate the 2295 Lagrangians (BFS words over 23 Sp_8(Z) generators), apply the structure
# change (permutation + zeta8-phase on the lifted 16x256 array), keep kernels whose 16 anchor squares
# D[al]/D[0] are all squares (codomain stays in the field), step a random one, solve the 15 anchor signs
# (b_0 = 1) by brute force against the codomain's Riemann relations, certify (relations + Igusa J).
import sys, pickle, time, random, itertools as it, numpy as np
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import field, theta_maps as T, riemann as R, schottky as SCH
from step import dup_Vp2, M_block
P = 19; F = field.Fq2Field(P); zeta8 = F.zeta8()
def z8(e): return zeta8**(e % 8)
st = pickle.load(open("start_F19.pkl","rb")); V16_0 = st["V16"]
# ---------------- codes: F_{19^2} element <-> int code x + 19 y ; numpy helpers
def enc(v): return v.x + P*v.y
def dec(c): return F.elt(int(c) % P, (int(c)//P) % P)
def enc_arr(V):  # list of lists of Fq2 -> numpy int64 array
    return np.array([[enc(v) for v in row] for row in V], dtype=np.int64)
def mul(A, B):
    ax, ay = A % P, (A // P) % P; bx, by = B % P, (B // P) % P
    return ((ax*bx - ay*by) % P) + P*((ax*by + ay*bx) % P)
def neg(A): return ((P - A % P) % P) + P*((P - (A // P) % P) % P)
def fadd(x, y): return (x % P + y % P) % P + P*(((x // P) % P + (y // P) % P) % P)
def inv(A):
    x, y = A % P, (A // P) % P; n = (x*x + y*y) % P; ni = pow(int(n), P-2, P) if n != 0 else 0
    return (x*ni % P) + P*((-y*ni) % P)
def is_square(A):
    if A == 0: return True
    r = np.array(1, dtype=np.int64); b = A.copy(); e = (P*P - 1)//2
    while e:
        if e & 1: r = mul(r, b)
        b = mul(b, b); e >>= 1
    return int(r) == 1
# ---------------- lifted arrays
def lift_np(V16):      # V16: 16x16 codes -> 16x256 codes
    V = np.zeros((16,256), dtype=np.int64)
    for al in range(16):
        for k4 in range(256):
            bpr, kdiv = T.bpr_of(k4), T.kdiv_of(k4)
            v = V16[al, bpr]; V[al, k4] = neg(v) if T.dot_parity(al, kdiv) else v
    return V
def project_np(V): return np.array([[V[al, T.k4_of(bpr,0)] for bpr in range(16)] for al in range(16)], dtype=np.int64)
def to_Fq2(V16np): return [[dec(int(v)) for v in row] for row in V16np]
# ---------------- generators: index permutations + zeta8 exponents on the 4096 lifted entries
def bits(j): return [(j>>k)&1 for k in range(4)]
def digs(k4): return [(k4//(4**k))%4 for k in range(4)]
def code(d): return sum((d[k]%4)*4**k for k in range(4))
def codeb(b): return sum((b[k]&1)*4**k for k in range(4))
def gen_S():
    Pm = np.zeros(4096, dtype=np.int64); E = np.zeros(4096, dtype=np.int64)
    for alp in range(16):
        av = bits(alp); bprp_row = sum(av[k]<<k for k in range(4))   # row index = al' as bit code = alp
        for bp in range(256):
            d = digs(bp); bpr = T.bpr_of(bp)
            Pm[alp*256+bp] = bpr*256 + codeb(av)                      # old[bpr', al'-code]
            e = 2*sum(av[k]*d[k] for k in range(4)) + 4*T.dot_parity(alp, bpr)
            E[alp*256+bp] = e % 8
    return Pm, E
def gen_T(B):
    Pm = np.zeros(4096, dtype=np.int64); E = np.zeros(4096, dtype=np.int64)
    for alp in range(16):
        av = bits(alp); Ba = [sum(B[i][j]*av[j] for j in range(4)) for i in range(4)]
        e = (-sum(av[i]*Ba[i] for i in range(4)) - 2*sum(av[i]*B[i][i] for i in range(4))) % 8
        for bp in range(256):
            d = digs(bp); b0 = code([(d[k] + Ba[k] + B[k][k]) % 4 for k in range(4)])
            Pm[alp*256+bp] = alp*256 + b0; E[alp*256+bp] = e
    return Pm, E
def gen_D(L):
    Li = np.array(L, dtype=np.int64); Li = np.array([[int(round(x)) for x in row] for row in np.linalg.inv(Li.astype(float))], dtype=np.int64)
    Pm = np.zeros(4096, dtype=np.int64); E = np.zeros(4096, dtype=np.int64)
    for alp in range(16):
        av = bits(alp); aln = sum((sum(L[k][i]*av[k] for k in range(4)) % 2) << i for i in range(4))
        for bp in range(256):
            d = digs(bp); b0 = sum((int(sum(Li[i][k]*d[k] for k in range(4))) % 4)*4**i for i in range(4))
            Pm[alp*256+bp] = aln*256 + b0
    return Pm, E
def Emat_of(i, j): return [[1 if (r == i and c == j) else 0 for c in range(4)] for r in range(4)]
ZOO = []   # (name, mod2 action on (alpha;beta) 8-tuple, perm, exp)
def act_S(m): return (tuple(m[4:]), tuple(m[:4]))
def act_T(B): return lambda m: (tuple(m[:4]), tuple((m[4+k] + sum(B[k][j]*m[j] for j in range(4))) % 2 for k in range(4)))   # LINEAR part (Lagrangian orbit)
def act_D(L):
    Li = np.array([[int(round(x)) for x in row] for row in np.linalg.inv(np.array(L, dtype=float))], dtype=np.int64)
    return lambda m: (tuple(int(sum(L[k][r]*m[k] for k in range(4))) % 2 for r in range(4)), tuple(int(sum(Li[r][k]*m[4+k] for k in range(4))) % 2 for r in range(4)))
def apply8(m, act): a, b = act(m); return tuple(a)+tuple(b)
ZOO.append(("S", act_S, *gen_S()))
for i in range(4):
    B = Emat_of(i,i); ZOO.append(("T_%d%d"%(i,i), act_T(B), *gen_T(B)))
for i in range(4):
    for j in range(i+1,4):
        B = [[Emat_of(i,j)[r][c] + Emat_of(j,i)[r][c] for c in range(4)] for r in range(4)]
        ZOO.append(("T_%d%d"%(i,j), act_T(B), *gen_T(B)))
for i in range(4):
    for j in range(i+1,4):
        Ls = [[1 if (r == c and r not in (i,j)) else (1 if (r == i and c == j) or (r == j and c == i) else 0) for c in range(4)] for r in range(4)]
        ZOO.append(("Dswap%d%d"%(i,j), act_D(Ls), *gen_D(Ls)))
        Lh = [[1 if r == c else (1 if (r == i and c == j) else 0) for c in range(4)] for r in range(4)]
        ZOO.append(("Dshear%d%d"%(i,j), act_D(Lh), *gen_D(Lh)))
ZD = {z[0]: z for z in ZOO}
# compose: word applied left to right. child = compose(parent(P,E), gen(Pg,Eg)):
#   V_g[i] = z^{Eg[i]} V[Pg[i]];  V_parent[j] = z^{E[j]} V0[P[j]]  =>  V_child[i] = z^{Eg[i] + E[Pg[i]]} V0[P[Pg[i]]]
def compose(P, E, Pg, Eg): return P[Pg], (Eg + E[Pg]) % 8
# ---------------- BFS over Lagrangians with composed (perm, exp)
def lag_key(basis):
    rows = [list(b) for b in basis]; piv = []
    for c in range(8):
        p = next((r for r in range(len(rows)) if rows[r][c] and r not in piv), None)
        if p is None: continue
        for r in range(len(rows)):
            if r != p and rows[r][c]: rows[r] = [(rows[r][k] + rows[p][k]) % 2 for k in range(8)]
        piv.append(p)
    return tuple(sorted(tuple(r) for r in rows if any(r)))
K0 = tuple(tuple(1 if k == i else 0 for k in range(8)) for i in range(4))
WORDS = {lag_key(K0): ([], np.arange(4096, dtype=np.int64), np.zeros(4096, dtype=np.int64))}
frontier = list(WORDS.keys()); t0 = time.time()
while frontier:
    nf = []
    for key in frontier:
        w, Pw, Ew = WORDS[key]
        for (nm, act, Pg, Eg) in ZOO:
            nb = tuple(apply8(b, act) for b in key); nk = lag_key(nb)
            if nk not in WORDS:
                Pc, Ec = compose(Pw, Ew, Pg, Eg); WORDS[nk] = (w + [nm], Pc, Ec); nf.append(nk)
    frontier = nf
print("Lagrangians reached: %d (expect 2295); max word length %d; %.0fs" % (len(WORDS), max(len(v[0]) for v in WORDS.values()), time.time()-t0))
pickle.dump(WORDS, open("lagrangian_words_py.pkl","wb"))
# ---------------- structure change on the current lifted array: V_gamma = zeta8^{E} * Vflat[P]
ZPOW = np.array([enc(z8(e)) for e in range(8)], dtype=np.int64)
def structure_change(Vflat, Pw, Ew):
    out = Vflat[Pw]
    ph = ZPOW[Ew]
    # multiply pairwise (vectorized over 4096 entries)
    ax, ay = out % P, (out // P) % P; bx, by = ph % P, (ph // P) % P
    return ((ax*bx - ay*by) % P) + P*((ax*by + ay*bx) % P)
# ---------------- the step for a given (Pw, Ew) on the current state V (16x256 codes)
T2c = [T.code2(u) for u in range(16)]
def anchor_squares(a):
    D = np.zeros(16, dtype=np.int64)
    for al in range(16):
        s = 0
        for e in range(16): s = fadd(s, mul(a[e], a[al ^ e]))
        D[al] = s
    return D
def inst_arrays(insts):
    """precompute per instance: for each of the 4 sums, the list of (index i+t, index j+t, sign)."""
    out = []
    for (i,j,k,l,ip,jp,kp,lp,chi) in insts:
        sums = []
        for (a,b) in ((i,j),(k,l),(ip,jp),(kp,lp)):
            terms = [(T.add4(a, T2c[u]), T.add4(b, T2c[u]), -1 if T.dot_parity(u, chi) else 1) for u in range(16)]
            sums.append(terms)
        out.append(sums)
    return out
def relations_hold_vec(Qc, insts_arr):
    """Qc: (ncand, 256) codes. Returns boolean array: relation holds (lhs==rhs) for all instances with lhs != 0."""
    nc = Qc.shape[0]; ok = np.ones(nc, dtype=bool)
    for sums in insts_arr:
        vals = []
        for terms in sums:
            acc = np.zeros((nc, 2), dtype=np.int64)
            for (ia, ib, s) in terms:
                pr = mul(Qc[:, ia], Qc[:, ib])
                if s < 0: pr = ((P - pr % P) % P) + P*((P - (pr // P) % P) % P)
                acc[:, 0] = (acc[:, 0] % P + pr % P) % P + P*(((acc[:, 0] // P) % P + (pr // P) % P) % P)
            vals.append(acc[:,0])
        L = mul(vals[0], vals[1]); Rr = mul(vals[2], vals[3])
        nz = L != 0
        ok &= (~nz) | (L == Rr)
    return ok
def step_kernel(V, Pw, Ew, insts_arr, rng):
    Vg = structure_change(V.reshape(-1), Pw, Ew).reshape(16,256)
    a = Vg[:, 0]                                    # 16 first-kind (codes)
    D = anchor_squares(a)
    ratios = [mul(D[al], inv(D[0])) for al in range(16)]
    sq = [is_square(r) for r in ratios]
    if not all(sq): return None, "nonsquare anchors"
    rts = [dec(int(r)).sqrt() for r in ratios]        # Fq2 square roots (b_0 = 1)
    if any(r is None for r in rts): return None, "sqrt failed"
    # M block on Vg (lifted): M[al,bpr] = sum_e Vg[al^e, k4(bpr)] * Vg[e, k4(bpr)]
    k4b = [T.k4_of(bp,0) for bp in range(16)]
    M = np.zeros((16,16), dtype=np.int64)
    for al in range(16):
        for bp in range(16):
            s = 0
            for e in range(16): s = fadd(s, mul(Vg[al ^ e, k4b[bp]], Vg[e, k4b[bp]]))
            M[al, bp] = s
    # W[k4, al] = liftsign * M[al,bpr(k4)] / b_al  with b_al = eps_al * sqrt(ratio_al), b_0 = 1  -> candidates eps in {+-1}^15
    binv = [inv(enc(rts[al])) for al in range(16)]
    W = np.zeros((256,16), dtype=np.int64)
    for k4 in range(256):
        bpr, kdiv = T.bpr_of(k4), T.kdiv_of(k4)
        for al in range(16):
            if T.parity(al, bpr) == 0 and D[al] != 0:
                v = mul(M[al, bpr], binv[al])
                W[k4, al] = neg(v) if T.dot_parity(al, kdiv) else v
    E15 = np.array(list(it.product([1,-1], repeat=15)), dtype=np.int64)   # (32768, 15)
    Wx = W % P; Wy = (W // P) % P
    # Q'(eps)[k4] = W[k4,0] + sum_{al>=1} eps_al W[k4,al]
    base = W[:, 0]
    Qx = (Wx[:, 1:] @ E15.T).T % P; Qy = (Wy[:, 1:] @ E15.T).T % P      # (32768, 256)
    Qx = (Qx + base % P) % P; Qy = (Qy + (base // P) % P) % P
    Qc = Qx + P*Qy
    ok = relations_hold_vec(Qc, insts_arr)
    sols = np.where(ok)[0]
    if len(sols) == 0: return None, "no anchor pattern"
    eps = E15[sols[0]]
    Vp16 = np.zeros((16,16), dtype=np.int64)
    for al in range(16):
        bal = enc(rts[al]) if al == 0 or eps[al-1] == 1 else neg(enc(rts[al]))
        binv_al = inv(bal)
        for bp in range(16):
            if T.parity(al, bp) == 0 and D[al] != 0: Vp16[al, bp] = mul(M[al, bp], binv_al)
    return (Vp16, len(sols)), "ok"
insts = R.random_instances(11, 40)
insts_arr = inst_arrays(insts)
rng = random.Random(2026)
V16 = enc_arr(V16_0); V16 = project_np(lift_np(V16))
print("start: J == 0 ? %s" % (SCH.J_of(to_Fq2(V16))[0] == 0))
order = list(WORDS.keys()); rng.shuffle(order)
for s in range(12):
    V = lift_np(V16); t0 = time.time()
    good = []; tried = 0
    for key in order[:400]:                     # scan a random subset of kernels for square-friendly ones
        w, Pw, Ew = WORDS[key]
        Vg = structure_change(V.reshape(-1), Pw, Ew).reshape(16,256); a = Vg[:, 0]
        Ds = anchor_squares(a)
        if Ds[0] == 0: continue
        ratios = [mul(Ds[al], inv(Ds[0])) for al in range(16)]
        if all(is_square(r) for r in ratios): good.append(key)
        tried += 1
        if len(good) >= 6: break
    if not good: print("step %d: no square-friendly kernel among %d scanned" % (s+1, tried)); break
    key = rng.choice(good); w, Pw, Ew = WORDS[key]
    res, status = step_kernel(V, Pw, Ew, insts_arr, rng)
    if res is None: print("step %d: kernel %s -> %s" % (s+1, w, status)); continue
    Vp16, nsol = res
    V16 = Vp16
    Vp_F = to_Fq2(V16); Qp = T.Q_from_V16(Vp_F)
    summ = R.checker(Qp, R.random_instances(31+s, 200)); J = SCH.J_of(Vp_F)[0]
    nz = int(np.sum(V16 != 0))
    print("step %d: kernel word %s (%d square-friendly found of %d scanned); %d anchor solutions (2^%.1f); codomain relations violations %d/%d; J == 0 ? %s ; nonzero %d  [%.0fs]" % (
        s+1, w, len(good), tried, nsol, float(np.log2(max(nsol,1))), summ["n_violations"], summ["n_instances"]-summ["n_degenerate"], J == 0, nz, time.time()-t0))
    sys.stdout.flush()
pickle.dump({"V16": [[str(x) for x in row] for row in to_Fq2(V16)]}, open("walk_state.pkl","wb"))
