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
# ---------------- anchor solver in numpy over F_19^4
E = np.array(list(it.product([1,-1], repeat=16)), dtype=np.int64)
def solve_anchors(Wk, insts):
    Wv = np.array([[kvec(w) for w in row] for row in Wk], dtype=np.int64)        # (256,16,4)
    Qv = np.einsum('ce,ked->ckd', E, Wv) % P                                      # (65536,256,4)
    def S(i, j, chi):
        acc = np.zeros((65536,4), dtype=np.int64)
        for u in range(16):
            t = T.code2(u); sgn = -1 if T.dot_parity(u, chi) else 1
            acc = (acc + sgn*kmul_vec(Qv[:, T.add4(i,t), :], Qv[:, T.add4(j,t), :])) % P
        return acc
    viol = np.zeros(65536, dtype=bool)
    for (i,j,k,l,ip,jp,kp,lp,chi) in insts:
        if chi == 0: continue
        L = kmul_vec(S(i,j,chi), S(k,l,chi)); Rr = kmul_vec(S(ip,jp,chi), S(kp,lp,chi))
        nz = (L != 0).any(axis=1)
        viol |= nz & (L != Rr).any(axis=1)
    return np.where(~viol)[0]
def step(V16, insts):
    a = a_from_V16(V16); Vp2 = dup_Vp2(a); M = M_block(V16)
    b = [Vp2[al][0].nth_root(2) for al in range(16)]
    for al in range(16): assert b[al]**2 == Vp2[al][0]
    W = [[K(0)]*16 for _ in range(256)]
    for k4 in range(256):
        bpr, kdiv = T.bpr_of(k4), T.kdiv_of(k4)
        for al in range(16):
            if T.parity(al, bpr) == 0 and b[al] != 0:
                v = M[al][bpr]/b[al]
                W[k4][al] = v if not T.dot_parity(al, kdiv) else -v
    sols = solve_anchors(W, insts)
    if len(sols) == 0: return None, 0
    eps = E[sols[0]]
    Vp16 = [[K(0) for _ in range(16)] for _ in range(16)]
    for al in range(16):
        bal = b[al] if eps[al] == 1 else -b[al]
        for bpr in range(16):
            if T.parity(al, bpr) == 0 and b[al] != 0: Vp16[al][bpr] = M[al][bpr]/bal
    return Vp16, len(sols)
insts = R.random_instances(int(11), int(40))
a0 = a_from_V16(V16); D0 = dup_Vp2(a0)
K2 = GF(P**2, 'z', modulus="conway")
sub = K2.hom([K.gen()**((P**4-1)//(P**2-1))], K)   # embedding GF(19^2) -> GF(19^4)
imgs = set(sub(x) for x in K2)
print("start constants in the GF(19^2) subfield:", all(v in imgs for row in V16 for v in row if v != 0))
print("first-kind a_eps in subfield:", all(v in imgs for v in a0 if v != 0))
for al in range(4):
    print("D[%d] in subfield: %s ; is_square: %s" % (al, D0[al][0] in imgs, D0[al][0].is_square()))
V = V16; t0 = time.time()
for s in range(6):
    Vp, nsol = step(V, insts)
    if Vp is None: print("step %d: NO consistent anchors" % (s+1)); break
    summ = R.checker(T.Q_from_V16(Vp), R.random_instances(int(23+s), int(200)))
    J = SCH.J_of(Vp)[0]
    nz = sum(1 for al in range(16) for be in range(16) if Vp[al][be] != 0)
    print("step %d: %d anchor patterns (2^%.2f); codomain relations violations %d/%d; J == 0 ? %s ; nonzero %d  [%.0fs]" % (
        s+1, nsol, float(np.log2(nsol)), summ["n_violations"], summ["n_instances"]-summ["n_degenerate"], J == 0, nz, time.time()-t0))
    V = Vp
pickle.dump({"V16": V16}, open("start_F19_4.pkl","wb"))
