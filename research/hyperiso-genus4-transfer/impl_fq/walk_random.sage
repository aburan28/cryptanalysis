# RANDOM (2,2,2,2)-WALK over GF(19^2) in a fixed field: kernels = the 2295 Lagrangians (BFS words over the
# 23 Sp_8(Z) generators, applied to the lifted (2,2) arrays); per state, keep only kernels whose 16 anchor
# squares D[al]/D[0] are all squares (codomain stays in the field); step a random one; anchors by 2^15
# brute force against the codomain's relations (b_0 = 1); certify (relations + Igusa J).
import sys, json, time, random as pyrandom, itertools as it, numpy as np
sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core")
import theta_maps as T, riemann as R, schottky as SCH
from step import dup_Vp2, M_block
P = 19; F = GF(P**2, 'i', modulus=x**2+1); I = F.gen()
zeta8 = F.multiplicative_generator()**((P**2-1)//8); assert zeta8**4 == -1
def z8(e): return zeta8**(e % 8)
# ---------------- start (transport, as in transport_start.py but over GF(19^2))
pairs = json.load(open("../impl_m3/transport_pairs.json"))["pairs"]
d = json.load(open("../impl_m3/g4_data.json")); a_br = d["a"]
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
def root4(x_int):
    x = F(x_int % P); rts = [r for r in F if r**4 == x] if False else None
    # every F_19 element is a 4th power in F_{19^2}: take x^e with e = inverse of 4 mod (19^2-1)/? -> use discrete log free method: solve via sqrt twice
    r = x.sqrt().sqrt(); assert r**4 == x; return r
(c0, S0, z0) = pairs[0]; S0 = tuple(S0); W0 = W_of(S0); f0 = factor(W0); sign0 = 1 if W0 > 0 else -1
primes = set(f0.keys())
for (c, part, z) in pairs: primes |= set(factor(W_of(tuple(part))).keys())
rho = {p: root4(p) for p in primes}; rho[-1] = zeta8
V16 = [[F(0)]*16 for _ in range(16)]
for (c, part, z) in pairs:
    al, be = c; S = tuple(part); W = W_of(S); f = factor(W); sgn = 1 if W > 0 else -1
    val = z8(int(z))
    for p in set(f)|set(f0):
        e = f.get(p,0) - f0.get(p,0)
        val = val * (rho[p]**e if e >= 0 else rho[p].inverse()**(-e))
    if sgn*sign0 < 0: val = val*rho[-1]
    V16[al][be] = val
# ---------------- lifted arrays
def lift(V16):      # 16 x 256
    V = [[None]*256 for _ in range(16)]
    for al in range(16):
        for k4 in range(256):
            bpr, kdiv = T.bpr_of(k4), T.kdiv_of(k4)
            V[al][k4] = V16[al][bpr] if not T.dot_parity(al, kdiv) else -V16[al][bpr]
    return V
def project(V):
    return [[V[al][T.k4_of(bpr,0)] for bpr in range(16)] for al in range(16)]
def bits4(j): return [(j>>k)&1 for k in range(4)]
def digs4(k4): return [(k4//(4**k))%4 for k in range(4)]
def code_of(digs): return sum((digs[k]%4)*4**k for k in range(4))
def code_bits(b): return sum((b[k]&1)*4**k for k in range(4))
# ---------------- structure-change rules on lifted arrays (impl_m6/structure.py), generic field
def rule_S(V):
    out = [[None]*256 for _ in range(16)]
    for alp in range(16):
        av = bits4(alp)
        for bp in range(256):
            d = digs4(bp); bprp = code_of([x%2 for x in d])       # base-4 code of the mod-2 bits = bit code value
            bpr_bits = code_bits([x%2 for x in d])                # as a 4-bit int (same digits)
            out[alp][bp] = z8(2*sum(av[k]*d[k] for k in range(4))) * (-1 if T.dot_parity(alp, bpr_bits) else 1) * V[bprp][code_of(av)]
    return out
def rule_T(V, B):           # B: 4x4 integer symmetric
    dB = [B[k][k] for k in range(4)]; out = [[None]*256 for _ in range(16)]
    for alp in range(16):
        av = bits4(alp)
        Ba = [sum(B[i][j]*av[j] for j in range(4)) for i in range(4)]
        e1 = sum(av[i]*Ba[i] for i in range(4)); e2 = sum(av[i]*dB[i] for i in range(4))
        ph = z8(-e1) * (zeta8**2)**(-e2)                          # zeta8^{-a'Ba} i^{-a'.diagB}
        for bp in range(256):
            d = digs4(bp); b0 = code_of([(d[k] + Ba[k] + dB[k]) % 4 for k in range(4)])
            out[alp][bp] = ph * V[alp][b0]
    return out
def rule_D(V, L):           # L: 4x4 integer invertible over Z
    Li = matrix(ZZ, L).inverse()
    out = [[None]*256 for _ in range(16)]
    for alp in range(16):
        av = bits4(alp)
        al_new = code_bits([sum(L[k][i]*av[k] for k in range(4)) % 2 for i in range(4)])   # L^t al'
        for bp in range(256):
            d = digs4(bp); b0 = code_of([int(sum(Li[i][k]*d[k] for k in range(4))) % 4 for i in range(4)])
            out[alp][bp] = V[al_new][b0]
    return out
E = lambda i, j: [[1 if (r == i and c == j) else 0 for c in range(4)] for r in range(4)]
ZOO = [("S", None, None, lambda m: (m[4:], m[:4]))]           # mod-2 action on (alpha;beta) tuples
for i in range(4):
    B = E(i,i); ZOO.append(("T_%d%d"%(i,i), B, None, (lambda B: (lambda m: (m[:4], tuple((m[4+k] + sum(B[k][j]*m[j] for j in range(4)) + B[k][k]) % 2 for k in range(4)))))(B)))
for i in range(4):
    for j in range(i+1,4):
        B = [[E(i,j)[r][c] + E(j,i)[r][c] for c in range(4)] for r in range(4)]
        ZOO.append(("T_%d%d"%(i,j), B, None, (lambda B: (lambda m: (m[:4], tuple((m[4+k] + sum(B[k][j]*m[j] for j in range(4)) + B[k][k]) % 2 for k in range(4)))))(B)))
for i in range(4):
    for j in range(i+1,4):
        Ls = [[1 if (r == c and r not in (i,j)) else (1 if (r == i and c == j) or (r == j and c == i) else 0) for c in range(4)] for r in range(4)]
        ZOO.append(("Dswap%d%d"%(i,j), None, Ls, (lambda L: (lambda m: (tuple(sum(L[k][r]*m[k] for k in range(4)) % 2 for r in range(4)), tuple(int(sum(matrix(ZZ, L).inverse()[r][k]*m[4+k] for k in range(4))) % 2 for r in range(4)))))(Ls)))
        Lh = E(i,j); Lh = [[1 if r == c else Lh[r][c] for c in range(4)] for r in range(4)]
        ZOO.append(("Dshear%d%d"%(i,j), None, Lh, (lambda L: (lambda m: (tuple(sum(L[k][r]*m[k] for k in range(4)) % 2 for r in range(4)), tuple(int(sum(matrix(ZZ, L).inverse()[r][k]*m[4+k] for k in range(4))) % 2 for r in range(4)))))(Lh)))
def apply_rule(name, V):
    for (nm, B, L, act) in ZOO:
        if nm == name:
            if nm == "S": return rule_S(V)
            if nm.startswith("T"): return rule_T(V, B)
            return rule_D(V, L)
# ---------------- BFS over Lagrangians: words w=[g1..gn] with g_n...g_1(K0) = L
K0 = tuple([1 if k < 4 else 0 for k in range(8)])
def lag_key(basis):        # basis: list of 4 vectors in F_2^8 -> canonical key (row-reduced tuple)
    rows = [list(b) for b in basis]; piv = []
    for c in range(8):
        p = next((r for r in range(len(rows)) if rows[r][c] and r not in piv), None)
        if p is None: continue
        for r in range(len(rows)):
            if r != p and rows[r][c]: rows[r] = [(rows[r][k] + rows[p][k]) % 2 for k in range(8)]
        piv.append(p)
    nz = sorted(tuple(r) for r in rows if any(r))
    return tuple(nz)
def span_action(basis, act):
    out = []
    for b in basis:
        aa, bb = act(tuple(int(x) for x in b)); out.append(tuple(int(x) for x in aa) + tuple(int(x) for x in bb))
    return tuple(out)
WORDS = {lag_key([tuple(1 if k == i else 0 for k in range(8)) for i in range(4)]): []}
frontier = list(WORDS.keys())
while frontier:
    nf = []
    for key in frontier:
        w = WORDS[key]
        basis = [np.array(b) for b in key]
        for (nm, B, L, act) in ZOO:
            nb = span_action(key, act); nk = lag_key(nb)
            if nk not in WORDS:
                WORDS[nk] = w + [nm]; nf.append(nk)
    frontier = nf
print("Lagrangians reached: %d (expect 2295); max word length %d" % (len(WORDS), max(len(w) for w in WORDS.values())))
import pickle; pickle.dump(WORDS, open("lagrangian_words.pkl","wb"))
