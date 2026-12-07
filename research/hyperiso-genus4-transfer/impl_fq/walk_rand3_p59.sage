# Random-kernel (2,2,2,2)-walk over F_19 with the field tower GF(19^{2^k}); arbitrary kernels via the
# validated structure changes (permutation + zeta8 phases, impl_m6), anchors by 2^15 brute force with the
# quadratic-form (B-matrix) formulation vectorized in numpy over F_19-vectors; certified at each step.
import sys, json, pickle, time, random as pyrandom, itertools as it, numpy as np
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import theta_maps as T, riemann as R, schottky as SCH
from step import a_from_V16, dup_Vp2, M_block
P = 59
class Tower:
    def __init__(self, deg, prev=None):
        self.deg = deg; self.K = GF(P**deg, 'w', modulus="conway"); self.prev = prev
        g = self.K.multiplicative_generator(); self.zeta8 = g**((P**deg-1)//8); assert self.zeta8**8 == 1
        if prev is not None:
            e = (P**deg - 1)//(P**prev.deg - 1); img = g**e
            self.emb = prev.K.hom([img], self.K)
        self.Mten = np.zeros((deg,deg,deg), dtype=np.int64)
        for i in range(deg):
            for j in range(deg):
                pr = self.K.gen()**i * self.K.gen()**j; v = pr.polynomial().list(); v = v + [0]*(deg-len(v))
                self.Mten[i,j,:] = [int(t) for t in v]
    def vec(self, x):
        v = x.polynomial().list(); return np.array([int(t) for t in v] + [0]*(self.deg-len(v)), dtype=np.int64)
    def embed(self, V16):
        out = []
        for row in V16:
            r = []
            for v in row:
                try: r.append(self.K(v))
                except TypeError: r.append(self.emb(v))
            out.append(r)
        return out
tw = Tower(4)
def fmul(A, B, tw_=None): return np.einsum('...i,...j,ijk->...k', A, B, (tw if tw_ is None else tw_).Mten) % P
# ---------- start in GF(19^4) (as in walk_fq5.sage)
pairs = json.load(open("../impl_m3/transport_pairs.json"))["pairs"]; d = json.load(open("../impl_m3/g4_data.json")); a_br = d["a"]
def Vs(S):
    r = 1
    for i in range(len(S)):
        for j in range(i+1, len(S)): r *= (S[i]-S[j])
    return r
def W_of(S4):
    Tt = [k for k in range(9) if k not in S4]; return Vs([a_br[i] for i in S4])*Vs([a_br[i] for i in Tt])
def factor(n):
    n = abs(n); f = {}; p = 2
    while p*p <= n:
        while n % p == 0: f[p] = f.get(p,0)+1; n //= p
        p += 1
    if n > 1: f[n] = f.get(n,0)+1
    return f
K = tw.K; zeta8 = tw.zeta8
def root4(x_int):
    x = K(x_int % P); r = x.nth_root(4); assert r**4 == x; return r
(c0, S0, z0) = pairs[0]; S0 = tuple(S0); W0 = W_of(S0); f0 = factor(W0); sign0 = 1 if W0 > 0 else -1
primes = set(f0.keys())
for (c, part, z) in pairs: primes |= set(factor(W_of(tuple(part))).keys())
rho = {p: root4(p) for p in primes}; rho[-1] = zeta8
V16 = [[K(0)]*16 for _ in range(16)]
for (c, part, z) in pairs:
    al, be = c; S = tuple(part); W = W_of(S); f = factor(W); sgn = 1 if W > 0 else -1
    val = zeta8**int(z)
    for p in set(f)|set(f0):
        e = f.get(p,0) - f0.get(p,0); val = val * (rho[p]**e if e >= 0 else rho[p].inverse()**(-e))
    if sgn*sign0 < 0: val = val*rho[-1]
    V16[al][be] = val
# ---------- kernels: Lagrangian words (pure combinatorics; reuse the python BFS result if present)
WORDS = pickle.load(open("lagrangian_words_py.pkl","rb"))
print("kernels: %d words" % len(WORDS))
# ---------- structure change on a Sage lifted array using (P,E) with zeta8 powers
ZP = [zeta8**e for e in range(8)]
def lift(V16):
    V = [[None]*256 for _ in range(16)]
    for al in range(16):
        for k4 in range(256):
            bpr, kdiv = T.bpr_of(k4), T.kdiv_of(k4)
            V[al][k4] = V16[al][bpr] if not T.dot_parity(al, kdiv) else -V16[al][bpr]
    return V
def project(V): return [[V[al][T.k4_of(bpr,0)] for bpr in range(16)] for al in range(16)]
def structure_change(V, Pw, Ew, tw_=None):
    ZPt = ZP if tw_ is None else [tw_.zeta8**e for e in range(8)]     # phases must live in the CURRENT field
    flat = [V[i//256][i%256] for i in range(4096)]
    return [[ZPt[int(Ew[i*256+j])] * flat[int(Pw[i*256+j])] for j in range(256)] for i in range(16)]
# ---------- anchor solver via quadratic forms, vectorized over F_19^deg-vectors
E15 = np.array(list(it.product([1,-1], repeat=15)), dtype=np.int64)      # (32768,15)
def solve_anchors(W, insts, tw):
    """W: 256x16 Sage elements, W[k4,0] fixed, W[k4,al] (al>=1) multiplied by eps_al.
    Q'(eps)[k4] = W[k4,0] + sum_{al>=1} eps_al W[k4,al].  Returns eps index list with zero violations."""
    Wv = np.array([[tw.vec(w) for w in row] for row in W])              # (256,16,deg)
    base = Wv[:, 0, :]                                                   # (256,deg)
    Wx = Wv[:, 1:, :]                                                    # (256,15,deg)
    # Qv[c, k4, :] = base[k4] + sum_al eps[c,al] Wx[k4,al,:]
    Qv = (np.tensordot(E15, Wx, axes=([1],[1])) + base[None, :, :]) % P   # (32768,256,deg)
    def S(a, b, chi):
        acc = np.zeros((32768, tw.deg), dtype=np.int64)
        for u in range(16):
            t = T.code2(u); sgn = -1 if T.dot_parity(u, chi) else 1
            pr = fmul(Qv[:, T.add4(a,t), :], Qv[:, T.add4(b,t), :], tw)
            acc = (acc + sgn*pr) % P
        return acc
    ok = np.ones(32768, dtype=bool)
    for (i,j,k,l,ip,jp,kp,lp,chi) in insts:
        L = fmul(S(i,j,chi), S(k,l,chi), tw); Rr = fmul(S(ip,jp,chi), S(kp,lp,chi), tw)
        ok &= (L == Rr).all(axis=1)
    return np.where(ok)[0]
def step(V16, word, Pw, Ew, insts, tw):
    V16 = tw.embed(V16); V = lift(V16); Vg = structure_change(V, Pw, Ew, tw)
    a = [Vg[al][0] for al in range(16)]
    D = [sum(a[e]*a[al ^^ e] for e in range(16)) for al in range(16)]
    if any(x == 0 for x in D): return "ZEROANCHOR", None          # a vanishing first-kind anchor: row signs not recoverable from (M)
    if not all(x.is_square() for x in D): return "EXTEND", None
    rts = [(D[al]/D[0]).sqrt() for al in range(16)]            # b_0 = 1
    k4b = [T.k4_of(bp,0) for bp in range(16)]
    M = [[sum(Vg[al ^^ e][k4b[bp]]*Vg[e][k4b[bp]] for e in range(16)) for bp in range(16)] for al in range(16)]
    binv = [r.inverse() for r in rts]
    W = [[tw.K(0)]*16 for _ in range(256)]
    for k4 in range(256):
        bpr, kdiv = T.bpr_of(k4), T.kdiv_of(k4)
        for al in range(16):
            if T.parity(al, bpr) == 0 and D[al] != 0:
                v = M[al][bpr]*binv[al]; W[k4][al] = v if not T.dot_parity(al, kdiv) else -v
    sols = solve_anchors(W, insts, tw)
    if len(sols) == 0: return "NOSOL", None
    # J over ALL surviving sign patterns (a valid pattern exists iff some survivor has J == 0):
    # V'[al,bp] = eps_al * base[al][bp]; pi_i = prod over the CKS coset; J = pi1^2+pi2^2+pi3^2-2(...)
    CK = sorted(set(c for cs in SCH.COSETS for c in cs))
    base = {(al,bp): M[al][bp]/rts[al] for (al,bp) in CK if T.parity(al,bp) == 0 and D[al] != 0}
    rows_in = [[al for (al,bp) in cs] for cs in SCH.COSETS]
    best = None; Jmin = None; best_eps = None
    for si in sols:
        eps = E15[si]
        sgn = [tw.K(1)] + [tw.K(1) if e == 1 else tw.K(-1) for e in eps]
        pis = []
        for cs, rows_ in zip(SCH.COSETS, rows_in):
            p = tw.K(1)
            for (al,bp) in cs:
                v = base.get((al,bp), tw.K(0)); p = p*sgn[al]*v
            pis.append(p)
        p1,p2,p3 = pis; J = p1*p1+p2*p2+p3*p3-2*(p1*p2+p1*p3+p2*p3)
        if J == 0: best = eps; Jmin = J; break
        if Jmin is None: Jmin = J; best = eps
    eps = best
    Vp16 = [[tw.K(0)]*16 for _ in range(16)]
    for al in range(16):
        bal = rts[al] if al == 0 or eps[al-1] == 1 else -rts[al]
        for bp in range(16):
            if T.parity(al, bp) == 0 and D[al] != 0: Vp16[al][bp] = M[al][bp]/bal
    return "OK", (Vp16, len(sols), D, Jmin)
insts = R.random_instances(int(13), int(24))
rng = pyrandom.Random(int(7))
keys = list(WORDS.keys()); rng.shuffle(keys)
V = V16; t0 = time.time()
for s in range(5):
    word, Pw, Ew = WORDS[keys[s]]
    status, res = step(V, word, Pw, Ew, insts, tw)
    if status == "EXTEND":
        tw = Tower(2*tw.deg, tw); print("step %d: kernel %s needs GF(19^%d)" % (s+1, " ".join(word), tw.deg)); sys.stdout.flush()
        status, res = step(V, word, Pw, Ew, insts, tw)
    if status != "OK": print("step %d: %s" % (s+1, status)); break
    Vp16, nsol, D, _J = res
    summ = R.checker(T.Q_from_V16(Vp16), R.random_instances(int(41+s), int(150))); J = SCH.J_of(Vp16)[0]
    nz = sum(1 for al in range(16) for be in range(16) if Vp16[al][be] != 0)
    print("step %d [GF(19^%d)]: kernel word '%s'; %d anchor patterns (2^%.1f); codomain relations violations %d/%d; J == 0 ? %s ; nonzero %d  [%.0fs]" % (
        s+1, tw.deg, " ".join(word), nsol, float(np.log2(max(nsol,1))), summ["n_violations"], summ["n_instances"]-summ["n_degenerate"], J == 0, nz, time.time()-t0))
    sys.stdout.flush(); V = Vp16
