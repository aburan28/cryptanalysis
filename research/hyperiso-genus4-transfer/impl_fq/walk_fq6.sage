# Finite-field walk in K = GF(19^4): transport the certified start into K, then standard-kernel steps
# with anchors solved by 2^16 brute force (numpy over F_19-vectors via K's multiplication tensor).
import sys, json, pickle, time, itertools as it, numpy as np
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import theta_maps as T, riemann as R, schottky as SCH
from step import a_from_V16, dup_Vp2, M_block
P = 19; K = GF(P**4, 'w', modulus="conway"); 
assert P % 4 == 3
def kvec(x): v = x.polynomial().list(); return v + [0]*(4-len(v))
def kof(v): return K(list(v))
zeta8 = K.multiplicative_generator()**((P**4-1)//8)
assert zeta8**4 == -1 and zeta8**8 == 1
# multiplication tensor
Mten = np.zeros((4,4,4), dtype=np.int64)
for i in range(4):
    for j in range(4):
        Mten[i,j,:] = kvec(kof([1 if t==i else 0 for t in range(4)])*kof([1 if t==j else 0 for t in range(4)]))
def kmul_vec(A, B):      # A,B arrays (...,4) -> product vectors (...,4)
    return np.einsum('...i,...j,ijk->...k', A, B, Mten) % P
# ---------------- transport the start into K (same recipe as transport_start.py)
pairs = json.load(open("../impl_m3/transport_pairs.json"))["pairs"]
d = json.load(open("../impl_m3/g4_data.json")); a = d["a"]
def Vs(S):
    r = 1
    for i in range(len(S)):
        for j in range(i+1, len(S)): r *= (S[i]-S[j])
    return r
def W_of(S4):
    Tt = [k for k in range(9) if k not in S4]
    return Vs([a[i] for i in S4])*Vs([a[i] for i in Tt])
def factor(n):
    n = abs(n); f = {}; p = 2
    while p*p <= n:
        while n % p == 0: f[p] = f.get(p,0)+1; n //= p
        p += 1
    if n > 1: f[n] = f.get(n,0)+1
    return f
def root4(x_int):
    x = K(x_int % P); r = x.nth_root(4); assert r**4 == x; return r
(c0, S0, z0) = pairs[0]; S0 = tuple(S0); W0 = W_of(S0); f0 = factor(W0); sign0 = 1 if W0 > 0 else -1
primes = set()
for (c, part, z) in pairs: primes |= set(factor(W_of(tuple(part))).keys())
primes |= set(f0.keys())
rho = {p: root4(p) for p in primes}; rho[-1] = zeta8
V16 = [[K(0) for _ in range(16)] for _ in range(16)]
for (c, part, z) in pairs:
    al, be = c; S = tuple(part); W = W_of(S); f = factor(W); sgn = 1 if W > 0 else -1
    val = zeta8**int(z)
    for p in set(f)|set(f0):
        e = f.get(p,0) - f0.get(p,0)
        val = val * (rho[p]**e if e >= 0 else rho[p]**(-e)**(-1) if False else rho[p].inverse()**(-e))
    if sgn*sign0 < 0: val = val * rho[-1]
    V16[al][be] = val
Q = T.Q_from_V16(V16)
summ = R.checker(Q, R.random_instances(int(7), int(300)) + R.fixed_instances())
print("START in GF(19^4): relations violations %d / %d ; J == 0 ? %s" % (summ["n_violations"], summ["n_instances"]-summ["n_degenerate"], SCH.J_of(V16)[0] == 0))
# ---------------- tower-aware machinery
import functools
class Tower:
    """Absolute Conway field GF(19^deg) with the Conway-compatible embedding of the previous level."""
    def __init__(self, deg, prev=None):
        self.deg = deg; self.K = GF(P**deg, 'w', modulus="conway")
        g = self.K.multiplicative_generator()
        assert g**((P**deg-1)//8) != 1
        self.prev = prev
        if prev is not None:
            e = (P**deg - 1)//(P**prev.deg - 1)
            img = self.K.multiplicative_generator()**e
            assert img**(P**prev.deg - 1) == 1
            self.emb = prev.K.hom([img], self.K)          # Conway norm-compatibility
        self.Mten = np.zeros((deg,deg,deg), dtype=np.int64)
        for i in range(deg):
            for j in range(deg):
                self.Mten[i,j,:] = self.vec(self.K.gen()**i * self.K.gen()**j)
    def vec(self, x):
        v = x.polynomial().list(); return np.array(v + [0]*(self.deg-len(v)), dtype=np.int64)
    def mul(self, A, B):
        return np.einsum('...i,...j,ijk->...k', A, B, self.Mten) % P
    def embed(self, V16):
        out = []
        for row in V16:
            r = []
            for v in row:
                try:
                    r.append(self.K(v))
                except TypeError:
                    r.append(self.emb(v))
            out.append(r)
        return out
E = np.array(list(it.product([1,-1], repeat=16)), dtype=np.int64)
tw = Tower(4)
def solve_anchors(Wk, insts, tw):
    """Efficient: Q'(eps)[k4] = sum_al eps_al W[k4,al]; each relation sum is a quadratic form
    eps^T B eps with B 16x16 over K; all 65536 candidates via Sage matrix products."""
    K = tw.K
    WM = matrix(K, 256, 16, [[Wk[k4][al] for al in range(16)] for k4 in range(256)])   # (256,16)
    Emat = matrix(ZZ, 65536, 16, [[int(e) for e in row] for row in E.tolist()])
    sol_mask = [True]*65536
    for (i,j,k,l,ip,jp,kp,lp,chi) in insts:
        if chi == 0: continue
        def qform(a, b):
            # B[al,be] = sum_t sgn(t) W[i+t,al] W[j+t,be]
            B = matrix(K, 16, 16)
            for u in range(16):
                t = T.code2(u); sgn = -1 if T.dot_parity(u, chi) else 1
                wi = WM.row(T.add4(a,t)); wj = WM.row(T.add4(b,t))
                B = B + sgn*matrix(K, 16, 16, lambda al, be, wi=wi, wj=wj: wi[al]*wj[be])
            return B
        vals = []
        for (a,b) in ((i,j),(k,l),(ip,jp),(kp,lp)):
            B = qform(a,b); EB = Emat*B                        # (65536,16)
            q = (Emat.elementwise_product(EB))*vector(K, [1]*16)   # (65536,) quadratic form values
            vals.append(q)
        L = [vals[0][c]*vals[1][c] for c in range(65536)]; Rr = [vals[2][c]*vals[3][c] for c in range(65536)]
        sol_mask = [m and (L[c] == Rr[c]) and (L[c] != 0 or True) for c, m in enumerate(sol_mask) if True] if False else [m and (L[c] == Rr[c]) for c, m in enumerate(sol_mask)]
    return [c for c, m in enumerate(sol_mask) if m]
def step(V16, insts, tw):
    V16 = tw.embed(V16)
    a = a_from_V16(V16); Vp2 = dup_Vp2(a); M = M_block(V16)
    if not all(Vp2[al][0].is_square() for al in range(16)):
        return "EXTEND", None, tw
    b = [Vp2[al][0].sqrt() for al in range(16)]
    W = [[tw.K(0)]*16 for _ in range(256)]
    for k4 in range(256):
        bpr, kdiv = T.bpr_of(k4), T.kdiv_of(k4)
        for al in range(16):
            if T.parity(al, bpr) == 0 and b[al] != 0:
                v = M[al][bpr]/b[al]; W[k4][al] = v if not T.dot_parity(al, kdiv) else -v
    sols = solve_anchors(W, insts, tw)
    if len(sols) == 0: return "NOSOL", None, tw
    eps = E[sols[0]]
    Vp16 = [[tw.K(0) for _ in range(16)] for _ in range(16)]
    for al in range(16):
        bal = b[al] if eps[al] == 1 else -b[al]
        for bpr in range(16):
            if T.parity(al, bpr) == 0 and b[al] != 0: Vp16[al][bpr] = M[al][bpr]/bal
    return "OK", (Vp16, len(sols)), tw
insts = R.random_instances(int(11), int(24))
V = V16; t0 = time.time()
for s in range(8):
    status, res, tw = step(V, insts, tw)
    if status == "EXTEND":
        tw = Tower(2*tw.deg, tw); print("step %d: anchors need a quadratic extension -> GF(19^%d)" % (s+1, tw.deg))
        status, res, tw = step(V, insts, tw)
    if status != "OK": print("step %d: %s" % (s+1, status)); break
    Vp16, nsol = res
    summ = R.checker(T.Q_from_V16(Vp16), R.random_instances(int(23+s), int(150)))
    J = SCH.J_of(Vp16)[0]
    nz = sum(1 for al in range(16) for be in range(16) if Vp16[al][be] != 0)
    print("step %d [GF(19^%d)]: %d anchor patterns (2^%.2f); codomain relations violations %d/%d; J == 0 ? %s ; nonzero %d  [%.0fs]" % (
        s+1, tw.deg, nsol, float(np.log2(nsol)), summ["n_violations"], summ["n_instances"]-summ["n_degenerate"], J == 0, nz, time.time()-t0))
    sys.stdout.flush()
    V = Vp16
