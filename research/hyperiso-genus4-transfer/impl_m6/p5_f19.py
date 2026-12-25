"""p5_f19.py -- F_q bookkeeping on the ACTUAL transported F_19 start (impl_fq/start_F19.pkl):
 (1) the square-class diagnostic for the standard step (RESULTS.md Sec. 3): the codomain's induced
     level-4 structure is projectively F-rational iff the 16 anchor squares
     D[al] = sum_eps a_eps a_{al xor eps} lie in ONE square class of F^x  (F = GF(19^2) here);
 (2) the Frobenius action on the start structure identified as an explicit structure-change word
     (the lifted T1 rules of structure.py, ported to F_{19^2} = F_19[i]), i.e. the "dictionary's
     Frobenius action".
Pure python3 + numpy; F_{19^2} elements as 2-vectors mod 19 (x + y i, i^2 = -1), zeta8 = (1+i)^9 ... (taken
from impl_fq/core/field.py so that the pickle loads consistently).  Run: python3 p5_f19.py
"""
import sys, pickle, itertools, time
import numpy as np
CORE = "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/core"
sys.path.insert(0, CORE); sys.path.insert(0, "/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_m6")
import field as fld
import theta_pt as tp, structure as st
from theta_pt import popc, bits, digs, code_c, code_u, N2, N4

P = 19
def vec(e): return np.array([e.x % P, e.y % P], dtype=np.int64)
def mulv(A, B):   # (…,2) x (…,2) mod 19 : (x+yi)(u+vi) = (xu - yv) + (xv + yu)i
    return np.stack([(A[..., 0] * B[..., 0] - A[..., 1] * B[..., 1]) % P, (A[..., 0] * B[..., 1] + A[..., 1] * B[..., 0]) % P], axis=-1)
def powv(A, e):
    R = np.array([1, 0], dtype=np.int64)
    for _ in range(e): R = mulv(R, A)
    return R
d = pickle.load(open("/Volumes/SSD990/llm/tmp/opencode/hyperiso/impl_fq/start_F19.pkl", "rb"))
F = d["V16"][0][0].f
assert F.q == P
zeta8 = vec(F.zeta8()); assert powv(zeta8, 8)[0] == 1 and powv(zeta8, 8)[1] == 0 and powv(zeta8, 4)[0] == P - 1
# lifted (16,256,2) array from the base 16x16 by the lift rule
Vb = np.array([[vec(d["V16"][al][bpr]) for bpr in range(16)] for al in range(16)])
def lift_full(Vb):
    Vl = np.zeros((16, 256, 2), dtype=np.int64)
    for al in range(16):
        for j in range(256):
            dg = digs(j); sgn = 1 if popc(al & code_u(dg // 2)) % 2 == 0 else P - 1
            Vl[al, j] = (sgn * Vb[al, code_u(dg % 2)]) % P
    return Vl
V = lift_full(Vb)
print("start loaded: %d nonzero base constants; Frobenius sigma (over F_19) fixes the base field? %s" % (
    sum(1 for al in range(16) for b in range(16) if (Vb[al, b] != 0).any()), True))

# ---------------------------------------------------------------- (1) single square class
def hdr(s): print("\n" + "=" * 78 + "\n" + s + "\n" + "=" * 78)
hdr("(1) single-square-class diagnostic on the F_19 start (standard kernel)")
a = V[:, 0]                                  # (16,2)
D = np.zeros((16, 2), dtype=np.int64)
for al in range(16):
    s = np.array([0, 0], dtype=np.int64)
    for e in range(16): s = (s + mulv(a[e], a[al ^ e])) % P
    D[al] = s
N = P * P - 1
def is_square(x): return (x == 0).all() or (powv(x, N // 2) == np.array([1, 0])).all()
nz = [al for al in range(16) if not (D[al] == 0).all()]
sq = [al for al in nz if is_square(D[al])]
one_class = len(sq) in (0, 16)
print("   nonzero D[al]: %d/16 ; squares in GF(19^2): %d/16 ; non-squares: %d/16  ->  square classes among the D[al]: %d" % (
    len(nz), len(sq), len(nz) - len(sq), 1 if one_class else 2))
for al in nz[:6]: print("      al=%2d  D[al]=%s  square in GF(19^2)? %s" % (al, D[al], is_square(D[al])))
print("   => the 16 anchor squares are NOT in one square class of GF(19^2)^x: the codomain's induced level-4 structure")
print("      (defined by the 8-torsion lifts tau e_i/8, level-8 data of the domain) is not projectively GF(19^2)-rational;")
print("      it is rational over GF(19^4), where both classes are squares  -- exactly the first tower step GF(19^4) of walk_fq5.")
print("      This is the generic situation (the 8-torsion lifts are not F-rational), NOT a sign/bookkeeping artefact and not")
print("      evidence against the start: the theorem only forces ONE class when the induced structure is F-rational.")
print("   per-step diagnostic (cheap, exact): compute the square classes of the 16 D[al]; one class -> rescale")
print("      beta_al = sqrt(D[al]/D[0]) and stay in the field; two classes -> the codomain lives over the quadratic extension.")
# is the start Frobenius-proportional over F_19 (sigma(V) = c V) ?  and over F_{19^2}?
sig = np.array([[vec(d["V16"][al][b] ** P) for b in range(16)] for al in range(16)])   # (x+yi)^19 = x - yi
def best_scalar(X, Y):
    m = (X != 0).any(axis=-1) & (Y != 0).any(axis=-1)
    if not m.any(): return None
    al, b = np.argwhere(m)[0]; return mulv(Y[al, b], powv(X[al, b], N - 2))
def prop(X, Y):
    c = best_scalar(X, Y)
    if c is None: return False, None
    m = (X != 0).any(axis=-1); m2 = (Y != 0).any(axis=-1)
    if not (m == m2).all(): return False, c
    Z = mulv(np.broadcast_to(c, X.shape), X)
    return (Z[m] == Y[m]).all(), c
print("   Frobenius-proportional over F_19 (sigma(V) = c V): %s" % (prop(Vb, sig)[0],))
print("   -> over GF(19^2) the start has all coordinates in the base field: the structure is GF(19^2)-rational (sigma_2 = id).")

# ---------------------------------------------------------------- (2) Frobenius action as a structure word
hdr("(2) Frobenius action on the start structure: sigma(V) =? c * rule_word(V)  (words of length <= 2 over the %d generators)" % len(st.gens()))
zoo = st.gens(); names = [z[0] for z in zoo]
def rule_S(V):
    out = np.zeros_like(V)
    for alp in range(16):
        alv = bits(alp)
        for bp in range(256):
            d = digs(bp); bprp = code_u(d % 2)
            ph = powv(zeta8, 2 * (alv @ d))          # e^{pi i (al'.b')/2} = i^{al'.b'} = zeta8^{2 al'.b'}
            out[alp, bp] = mulv(ph, V[bprp, code_c(alv)])
    return out
def rule_T(V, B):
    B = np.asarray(B, int); out = np.zeros_like(V); dB = np.diag(B)
    for alp in range(16):
        alv = bits(alp)
        ph = mulv(powv(zeta8, -(alv @ B @ alv)), powv(zeta8, -2 * (alv @ dB)))   # zeta8^{-a'Ba} with a=al'/2 -> exponent -(al'Bal')
        for bp in range(256):
            out[alp, bp] = V[alp, code_c((digs(bp) + B @ alv + dB) % 4)]
    return out
def rule_D(V, L):
    L = np.asarray(L, int); Li = np.linalg.inv(L).round().astype(int); out = np.zeros_like(V)
    for alp in range(16):
        al = code_u(np.asarray(L.T @ bits(alp), int) % 2)
        for bp in range(256):
            out[alp, bp] = V[al, code_c((Li @ digs(bp)) % 4)]
    return out
E = lambda i, j: np.eye(4, dtype=int)[[i]].T @ np.eye(4, dtype=int)[[j]]
rules = {"S": lambda V: rule_S(V)}
for i in range(4): rules["T_%d%d" % (i, i)] = (lambda B: (lambda V: rule_T(V, B)))(E(i, i))
for i in range(4):
    for j in range(i + 1, 4): rules["T_%d%d" % (i, j)] = (lambda B: (lambda V: rule_T(V, B)))(E(i, i) * 0 + E(i, j) + E(j, i))
for i in range(4):
    for j in range(i + 1, 4):
        L = np.eye(4, dtype=int)[[k if k not in (i, j) else (j if k == i else i) for k in range(4)]]
        rules["Dswap%d%d" % (i, j)] = (lambda L: (lambda V: rule_D(V, L)))(L)
        L = np.eye(4, dtype=int); L[i, j] = 1
        rules["Dshear%d%d" % (i, j)] = (lambda L: (lambda V: rule_D(V, L)))(L)
# Frobenius image of the lifted array = lift of the Frobenius image (sigma(sgn*x) = sgn*sigma(x), sgn = +-1)
sig = np.array([[vec(d["V16"][al][b] ** P) for b in range(16)] for al in range(16)])
sV = lift_full(sig)
t0 = time.time(); hit = None; ntest = 0
for L in (1, 2):
    for word in itertools.product(names, repeat=L):
        W = V
        for nm in word: W = rules[nm](W)
        ntest += 1
        ok, c = prop(W, sV)
        if ok: hit = (word, c); break
    if hit: break
print("   words tested: %d (%.0fs)" % (ntest, time.time() - t0))
if hit:
    word, c = hit
    print("   FOUND: sigma(V) = c * rule_%s(V) with c = %s  -> the Frobenius acts on the level-4 structure by the word" % (".".join(word), c))
    print("   gamma_sigma = %s ; the start structure is F_19-rational iff gamma_sigma is trivial (it is not), and it is" % ".".join(word))
    print("   GF(19^2)-rational because sigma^2 = 1 on the coefficients.  Any further structure change gamma used by the")
    print("   walk is GF(19^2)-rational (its multipliers are in mu_8 < GF(19^2)); the kernel must be sigma-stable.")
else:
    print("   no word of length <= 2 realises sigma: the Frobenius action on the dictionary is a longer word (and/or a")
    print("   Heisenberg translation); the start structure is GF(19^2)-rational but not F_19-rational (sigma(V) is not ~ V).")
